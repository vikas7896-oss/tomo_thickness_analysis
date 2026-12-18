#!/usr/bin/env python3
# =============================================================================
# tomo_thickness_v2_2.py   (v2.2: figure data workbook; analysis identical to v2.1)
# -----------------------------------------------------------------------------
# Quantitative apparent-thickness estimate for a set of cryo-ET reconstructions
# (written for in-vitro ASC speck tomograms, where ice thickness varies across
# the field, usually thicker in the shadow of the speck).
#
# What it does, per tomogram
#   1. Loads the volume and block-averages it to ~ANALYSIS_PIXEL_NM (never
#      upsamples).
#   2. Builds a "structure" feature: XY band-pass energy + XY gradient energy
#      (no filtering along Z, so the surfaces are not smeared further in Z).
#   3. Takes Gaussian-weighted XY patches and, for each, a Z profile of the
#      feature. Background is estimated once per tomogram (low percentile of
#      all profiles), so a slab that fills the box is detected rather than
#      silently discarded.
#   4. Boundaries = OUTERMOST threshold crossings (envelope of all material),
#      not the strongest interval. A side whose signal reaches the box edge is
#      flagged as CENSORED: the thickness there is a lower bound.
#   5. Fits smooth lower/upper surfaces to the patch estimates (robust,
#      iterative outlier rejection), then reports thickness both vertically
#      (along Z) and along the local surface normal (corrects slab tilt).
#   6. Optionally runs IMOD findsection (+ model2point) as an independent
#      estimate and compares it patch-by-patch.
#   7. Writes MRC maps (thickness, both surfaces, optional 3D slab mask),
#      a patch CSV, per-panel figures (PNG at FIG_DPI + PDF) and a QC montage.
#
# After all tomograms
#   * thickness_summary.csv (one row per tomogram)
#   * dataset figures: ranked thickness, histogram, findsection agreement,
#     XZ gallery, and (if VISUAL_REMOVED_LIST is given) kept-vs-removed
#     comparison with AUC and a Youden-optimal threshold (post hoc, descriptive).
#   * figure_data_workbook.xlsx (+ CSVs): every tomogram name with its rank and
#     histogram bin, so each bar/point in the dataset figures can be traced,
#     plus labelled copies of the histogram and ranked plot.
#
# "Apparent" thickness: measured in the reconstruction, so it includes
# missing-wedge elongation along Z. Report it as such.
#
# Run: edit CONFIG, then `python tomo_thickness_v2_2.py` from a terminal where
# IMOD is on PATH (findsection/model2point). Dependencies: numpy scipy mrcfile
# matplotlib. Parameter reference is at the end of this file.
# =============================================================================
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import csv, json, shutil, subprocess, traceback, math
import numpy as np
from scipy import ndimage as ndi

SCRIPT_VERSION = '2.1'   # ANALYSIS version: unchanged in v2.2 so cached results are reused
RELEASE = '2.2'

# ----------------------------- CONFIG ---------------------------------------
INPUT_DIR  = '/scratch/project/ltccet/Vikas_work/hASC_73kx/tomograms_job54_hASC_denoised_recons_byte'
OUTPUT_DIR = '/scratch/project/ltccet/Vikas_work/hASC_73kx/test/thickness_results_v2_115tomoset'
FILE_SUFFIXES = ('.mrc', '.rec', '.map')
NUM_WORKERS = 4
RESUME = True
VISUAL_REMOVED_LIST = ''        # optional .txt: one tomogram name per line (removed visually)

# Sampling and patches
ANALYSIS_PIXEL_NM = 2.5
PATCH_NM = 150.0                # Gaussian patch: +-2 sigma spans this width
STEP_NM = 50.0
EDGE_MARGIN_NM = 25.0
Z_EDGE_IGNORE_NM = 0.0          # crop reconstruction edge artefacts in Z

# Z-profile boundary detection
PROFILE_SMOOTH_NM = 5.0
BACKGROUND_PERCENTILE = 5.0
PEAK_PERCENTILE = 95.0
BOUNDARY_FRACTION = 0.25
MIN_RUN_NM = 10.0
MAX_GAP_NM = 30.0              # envelope grows from main body across gaps <= this; -1 = outermost (v2.0)
TUNING_FRACTIONS = (0.25, 0.35, 0.45, 0.55)   # extra QC panel; () to disable
CENSOR_EDGE_NM = 5.0
MIN_CONTRAST = 1.5
MIN_THICKNESS_NM = 20.0

# Surface model
SURFACE_MODEL = 'smooth'        # 'smooth' | 'poly2' | 'plane'
SURFACE_SMOOTH_NM = 100.0
SURFACE_MAX_RESIDUAL_NM = 40.0
SURFACE_ITERATIONS = 3
SURFACE_MIN_SUPPORT = 0.30
NORMAL_CORRECTION = True

# Per-tomogram summary
MIN_VALID_FRACTION = 0.60
LOWER_BOUND_FRACTION = 0.10
CENTRAL_FRACTION = 0.50
THRESHOLDS_NM = (150, 200, 250, 300)
DATASET_METRIC = 'median_nm'

# IMOD findsection
RUN_FINDSECTION = True
FINDSECTION_MODE = 'surface'    # 'surface' | 'highsd'
FINDSECTION_SIZE = '24,24,2'
FINDSECTION_BINNING = '2,2,2'
FINDSECTION_HIGH_SD = 3.0
FINDSECTION_EXTRA_ARGS = []
FINDSECTION_TIMEOUT_S = 1800

# Outputs and figures
WRITE_SLAB_MASK = 'analysis'    # 'analysis' | 'original' | 'none'
FIG_FORMATS = ('png', 'pdf')
FIG_DPI = 300
SAVE_PANELS = True
FIG_FONT_SIZE = 8
THICKNESS_DISPLAY_RANGE_NM = (0, 400)
THICKNESS_CMAP = 'viridis'
SCALE_BAR_NM = 100
GALLERY_N = 6

# Figure data export (v2.2; none of these trigger re-analysis)
DATASET_FIGURES_ONLY = False    # True: skip tomograms, rebuild dataset figures/workbook from cached summary.json
WRITE_WORKBOOK = True           # figure_data_workbook.xlsx (needs openpyxl; CSVs are always written)
LABELLED_FIGURES = True         # histogram with bin numbers + ranked plot with tomogram names
NAME_FONT_SIZE = 4              # tomogram-name labels on the named ranked plot
# -----------------------------------------------------------------------------

_NON_SIGNATURE = ('INPUT_DIR', 'OUTPUT_DIR', 'NUM_WORKERS', 'RESUME', 'VISUAL_REMOVED_LIST',
                  'FIG_FORMATS', 'FIG_DPI', 'SAVE_PANELS', 'FIG_FONT_SIZE',
                  'THICKNESS_DISPLAY_RANGE_NM', 'THICKNESS_CMAP', 'SCALE_BAR_NM', 'GALLERY_N',
                  'DATASET_METRIC', 'FILE_SUFFIXES', 'RELEASE', 'DATASET_FIGURES_ONLY',
                  'WRITE_WORKBOOK', 'LABELLED_FIGURES', 'NAME_FONT_SIZE')


def config():
    return {k: v for k, v in globals().items()
            if k.isupper() and k not in _NON_SIGNATURE and not k.startswith('_')}


def clean(x):
    """Make values JSON/CSV friendly (NaN -> None, numpy -> python)."""
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not math.isfinite(float(x)) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


# ----------------------------- I/O ------------------------------------------
def load_volume(path):
    import mrcfile
    with mrcfile.mmap(path, mode='r', permissive=True) as m:
        axes = [int(m.header.maps), int(m.header.mapr), int(m.header.mapc)]
        if sorted(axes) != [1, 2, 3]:
            raise ValueError(f'Invalid MRC axis mapping: {axes}')
        a = m.data.transpose([axes.index(i) for i in (3, 2, 1)])
        if a.ndim != 3 or min(a.shape) < 3:
            raise ValueError('Not a 3D volume')
        pix = np.array([m.voxel_size.z, m.voxel_size.y, m.voxel_size.x], float) / 10
        if not np.all(np.isfinite(pix) & (pix > 0)):
            raise ValueError('Invalid voxel size in header')
        b = np.maximum(1, np.floor(ANALYSIS_PIXEL_NM / pix + 0.5).astype(int))
        nz, ny, nx = np.array(a.shape) // b
        bz, by, bx = b
        out = np.empty((nz, ny, nx), np.float32)
        for z in range(nz):
            slab = np.asarray(a[z*bz:(z+1)*bz, :ny*by, :nx*bx], dtype=np.float32)
            out[z] = slab.reshape(bz, ny, by, nx, bx).mean(axis=(0, 2, 4))
        if not np.isfinite(out).all():
            raise ValueError('Non-finite voxels')
        info = dict(axes_standard=(axes == [3, 2, 1]), orig_shape=tuple(int(s) for s in a.shape),
                    orig_pix_nm=pix.tolist(), bin=b.tolist())
        return out, pix * b, info


def write_mrc(path, arr, voxel_nm_zyx):
    import mrcfile
    arr = np.ascontiguousarray(arr)
    with mrcfile.new(str(path), overwrite=True) as m:
        m.set_data(arr)
        z, y, x = (float(v) * 10 for v in voxel_nm_zyx)
        m.voxel_size = (x, y, z)


# ----------------------------- feature & profiles ---------------------------
def structure_feature(v):
    smooth = ndi.gaussian_filter(v, sigma=(0, 1, 1))
    band = smooth - ndi.gaussian_filter(smooth, sigma=(0, 3, 3))
    del smooth
    energy = band * band
    del band
    gy = ndi.sobel(v, axis=1) / 8
    gx = ndi.sobel(v, axis=2) / 8
    grad = gx * gx + gy * gy
    del gx, gy
    for e in (energy, grad):
        e /= max(float(np.mean(e, dtype=np.float64)), 1e-12)
    energy += grad
    return energy


def centres(n, pix):
    half = max(2, int(round(PATCH_NM / pix / 2)))
    margin = max(half, int(np.ceil(EDGE_MARGIN_NM / pix)))
    step = max(1, int(round(STEP_NM / pix)))
    c = np.arange(margin, n - margin, step)
    if not len(c):
        raise ValueError('XY field too small for configured patch')
    return c


def patch_profiles(energy, ys, xs, pix):
    dz, dy, dx = pix
    sig = (0, PATCH_NM / dy / 4, PATCH_NM / dx / 4)
    f = ndi.gaussian_filter(energy, sigma=sig, mode='reflect')
    P = f[:, ys][:, :, xs].astype(np.float64)                  # (nz, nyc, nxc)
    P = ndi.gaussian_filter1d(P, max(0.5, PROFILE_SMOOTH_NM / dz), axis=0, mode='nearest')
    return P


def profile_bounds(p, dz, bg, frac=None):
    """Envelope of the main body of material: start from the strongest
    above-threshold run and extend outward across gaps <= MAX_GAP_NM.
    Returns z_low, z_high (index units), contrast, flag, censored_low,
    censored_high, threshold."""
    frac = BOUNDARY_FRACTION if frac is None else frac
    n = len(p)
    peak = float(np.percentile(p, PEAK_PERCENTILE))
    contrast = peak / max(bg, 1e-12)
    if contrast < MIN_CONTRAST:
        return np.nan, np.nan, contrast, 'low_contrast', False, False, np.nan
    thr = bg + frac * (peak - bg)
    above = p > thr
    run = max(1, int(round(MIN_RUN_NM / dz)))
    lab, k = ndi.label(above)
    if k:
        sizes = np.bincount(lab.ravel())[1:]
        keep = np.concatenate([[False], sizes >= run])
        above = keep[lab]
    lab, k = ndi.label(above)
    if not k:
        return np.nan, np.nan, contrast, 'no_signal', False, False, thr
    runs = [(s_.start, s_.stop - 1) for (s_,) in ndi.find_objects(lab)]
    if MAX_GAP_NM < 0:
        lo, hi = runs[0][0], runs[-1][1]
    else:
        gap = int(round(MAX_GAP_NM / dz))
        m = max(range(k), key=lambda r: float(np.sum(p[runs[r][0]:runs[r][1] + 1] - thr)))
        a = b = m
        while a > 0 and runs[a][0] - runs[a - 1][1] - 1 <= gap:
            a -= 1
        while b < k - 1 and runs[b + 1][0] - runs[b][1] - 1 <= gap:
            b += 1
        lo, hi = runs[a][0], runs[b][1]
    edge = max(1, int(np.ceil(CENSOR_EDGE_NM / dz)))
    cl, ch = lo < edge, hi > n - 1 - edge

    def cross(i, j):
        return i + (thr - p[i]) / (p[j] - p[i]) if p[j] != p[i] else (i + j) / 2

    zl = -0.5 if cl else cross(lo - 1, lo)
    zh = n - 0.5 if ch else cross(hi, hi + 1)
    if (zh - zl) * dz < MIN_THICKNESS_NM:
        return np.nan, np.nan, contrast, 'too_thin', False, False, thr
    flag = 'censored_both' if (cl and ch) else 'censored_low' if cl else 'censored_high' if ch else 'ok'
    return zl, zh, contrast, flag, cl, ch, thr


# ----------------------------- surface model --------------------------------
def neighbour_outliers(Z, valid, exempt, maxres):
    bad = np.zeros(Z.shape, bool)
    ny, nx = Z.shape
    for j, i in zip(*np.where(valid & ~exempt)):
        sl = (slice(max(0, j-1), j+2), slice(max(0, i-1), i+2))
        nb = np.where(valid[sl], Z[sl], np.nan).copy()
        nb[min(j, 1), min(i, 1)] = np.nan
        if np.isfinite(nb).sum() >= 3 and abs(Z[j, i] - np.nanmedian(nb)) > 1.5 * maxres:
            bad[j, i] = True
    return bad


def fit_surface(Z, valid, exempt, Xnm, Ynm, step_nm):
    """Robust surface through patch estimates Z (nm). `exempt` points (censored,
    pinned to box edge) are never rejected. Returns surface, support, used."""
    used = valid & ~neighbour_outliers(Z, valid, exempt, SURFACE_MAX_RESIDUAL_NM)
    s_px = SURFACE_SMOOTH_NM / step_nm
    S = np.full(Z.shape, np.nan)
    for _ in range(max(1, SURFACE_ITERATIONS)):
        W = used.astype(float)
        if W.sum() < 3:
            return S, np.zeros(Z.shape, bool), used
        if SURFACE_MODEL == 'smooth':
            num = ndi.gaussian_filter(np.where(used, Z, 0.0), s_px, mode='constant')
            den = ndi.gaussian_filter(W, s_px, mode='constant')
            S = num / np.maximum(den, 1e-12)
        else:
            cols = [np.ones_like(Xnm), Xnm, Ynm]
            if SURFACE_MODEL == 'poly2':
                cols += [Xnm**2, Xnm*Ynm, Ynm**2]
            A = np.stack([c[used] for c in cols], 1)
            if len(A) < A.shape[1] + 1:
                return S, np.zeros(Z.shape, bool), used
            coef, *_ = np.linalg.lstsq(A, Z[used], rcond=None)
            S = sum(c * k for c, k in zip(cols, coef))
        resid = np.abs(Z - S)
        new = valid & ((resid <= SURFACE_MAX_RESIDUAL_NM) | exempt)
        if np.array_equal(new, used):
            break
        used = new
    # support = fraction of local Gaussian weight carried by accepted points
    den = ndi.gaussian_filter(used.astype(float), s_px, mode='constant')
    full = ndi.gaussian_filter(np.ones(Z.shape), s_px, mode='constant')
    support = (den / np.maximum(full, 1e-12)) >= SURFACE_MIN_SUPPORT
    return S, support, used


def fill_nearest(A):
    m = ~np.isfinite(A)
    if not m.any() or m.all():
        return A.copy()
    idx = ndi.distance_transform_edt(m, return_distances=False, return_indices=True)
    return A[tuple(idx)]


def normal_cos(Slo, Shi, sy, sx):
    mid = fill_nearest((Slo + Shi) / 2)
    if not np.isfinite(mid).all() or min(mid.shape) < 2:
        return np.ones(mid.shape)
    gy, gx = np.gradient(mid, sy, sx)
    return 1.0 / np.sqrt(1 + gx**2 + gy**2)


# ----------------------------- IMOD findsection -----------------------------
def model_points(model, workdir):
    exe = shutil.which('model2point')
    if exe is None:
        return None, 'model2point not on PATH'
    txt = Path(workdir) / (Path(model).stem + '_points.txt')
    for cmd in ([exe, '-float', '-object', '-contour', str(model), str(txt)],
                [exe, '-object', '-contour', str(model), str(txt)]):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0 and txt.exists():
            break
    else:
        return None, f'model2point failed: {r.stderr.strip()[-300:]}'
    pts = []
    for line in txt.read_text().splitlines():
        parts = line.split()
        if len(parts) >= 3:
            try:
                pts.append([float(v) for v in parts[-3:]])
            except ValueError:
                pass
    return (np.array(pts) if pts else None), f'{len(pts)} points'


def run_findsection(path, out):
    exe = shutil.which('findsection')
    if exe is None:
        return None, 'findsection not on PATH'
    cmd = [exe, '-tomo', str(path), '-size', FINDSECTION_SIZE]
    if FINDSECTION_BINNING:
        cmd += ['-binning', FINDSECTION_BINNING]
    models = []
    if FINDSECTION_MODE == 'highsd':
        cmd += ['-high', str(FINDSECTION_HIGH_SD), '-pitch', 'fs_pitch.mod']
        models = ['fs_pitch.mod']
    else:
        cmd += ['-surface', 'fs_surface.mod', '-pitch', 'fs_pitch.mod']
        models = ['fs_surface.mod', 'fs_pitch.mod']
    cmd += [str(a) for a in FINDSECTION_EXTRA_ARGS]
    for mname in models:
        (out / mname).unlink(missing_ok=True)
    try:
        r = subprocess.run(cmd, cwd=out, capture_output=True, text=True, timeout=FINDSECTION_TIMEOUT_S)
        log = f'$ {" ".join(cmd)}\n\n--- stdout ---\n{r.stdout}\n--- stderr ---\n{r.stderr}\nreturn code {r.returncode}\n'
    except subprocess.TimeoutExpired:
        (out / 'findsection.log').write_text(f'$ {" ".join(cmd)}\nTIMEOUT')
        return None, 'findsection timeout'
    (out / 'findsection.log').write_text(log)
    if r.returncode != 0:
        return None, f'findsection exit {r.returncode} (see findsection.log)'
    for mname in models:
        mp = out / mname
        if mp.exists():
            pts, msg = model_points(mp, out)
            if pts is not None and len(pts) >= 6:
                return pts, f'{mname}: {msg}'
    return None, 'findsection produced no usable model'


def findsection_to_grid(pts, orig_pix, Xnm, Ynm):
    """Model points (orig voxel index x,y,z) -> lower/upper Z (nm) on patch grid."""
    from scipy.interpolate import griddata
    dz, dy, dx = orig_pix
    x, y, z = pts[:, 0] * dx, pts[:, 1] * dy, pts[:, 2] * dz
    A = np.stack([np.ones_like(x), x, y], 1)
    if np.ptp(y) < 1e-6:
        A = A[:, :2]
    coef, *_ = np.linalg.lstsq(A, z, rcond=None)
    plane = A @ coef
    out = []
    for sel in (z < plane, z >= plane):
        if sel.sum() < 2:
            return None, None
        xs, ys_, zs = x[sel], y[sel], z[sel]
        G = None
        if np.ptp(ys_) > 1e-6 and np.ptp(xs) > 1e-6 and sel.sum() >= 3:
            try:
                G = griddata((xs, ys_), zs, (Xnm, Ynm), method='linear')
            except Exception:
                G = None
        if G is None:
            o = np.argsort(xs)
            G = np.interp(Xnm, xs[o], zs[o], left=np.nan, right=np.nan)
        out.append(G)
    return out[0], out[1]


# ----------------------------- figures ---------------------------------------
def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': FIG_FONT_SIZE, 'axes.titlesize': FIG_FONT_SIZE + 1,
                         'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none'})
    return plt


def save_fig(fig, base):
    for fmt in FIG_FORMATS:
        fig.savefig(f'{base}.{fmt}', dpi=FIG_DPI, bbox_inches='tight')


def scale_bar(ax, length_nm, extent):
    x0, x1, y0, y1 = extent
    w, h = x1 - x0, y1 - y0
    xs = x1 - 0.05 * w - length_nm
    ys = y0 + 0.06 * h
    ax.plot([xs, xs + length_nm], [ys, ys], color='white', lw=2.5, solid_capstyle='butt')
    ax.text(xs + length_nm / 2, ys + 0.03 * h, f'{length_nm:g} nm', color='white',
            ha='center', va='bottom', fontsize=FIG_FONT_SIZE - 1)


def draw_section(ax, img, extent, xnm, fit_lo, fit_hi, raw_lo, raw_hi, cens_lo, cens_hi,
                 fs_lo=None, fs_hi=None, title='', xlabel='X (nm)', legend=False):
    lo_, hi_ = np.percentile(img, [2, 98])
    ax.imshow(img, cmap='gray', origin='lower', extent=extent, vmin=lo_, vmax=hi_, aspect='equal')
    ax.plot(xnm, fit_lo, '-', color='cyan', lw=1.3, label='Lower surface (fit)')
    ax.plot(xnm, fit_hi, '-', color='yellow', lw=1.3, label='Upper surface (fit)')
    ax.plot(xnm, raw_lo, '.', color='cyan', ms=3, alpha=0.7)
    ax.plot(xnm, raw_hi, '.', color='yellow', ms=3, alpha=0.7)
    if cens_lo.any():
        ax.plot(xnm[cens_lo], raw_lo[cens_lo], 'v', color='red', ms=4, label='Censored (box edge)')
    if cens_hi.any():
        ax.plot(xnm[cens_hi], raw_hi[cens_hi], '^', color='red', ms=4)
    if fs_lo is not None:
        ax.plot(xnm, fs_lo, '--', color='magenta', lw=1, label='findsection')
        ax.plot(xnm, fs_hi, '--', color='magenta', lw=1)
    if SCALE_BAR_NM:
        scale_bar(ax, SCALE_BAR_NM, extent)
    ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])
    ax.set_title(title); ax.set_xlabel(xlabel); ax.set_ylabel('Z (nm)')
    if legend:
        ax.legend(loc='upper left', fontsize=FIG_FONT_SIZE - 2, framealpha=0.6)


def tomo_figures(R, out, name):
    plt = _plt()
    import matplotlib.colors as mcolors
    v, pix = R['v'], R['pix']
    dz, dy, dx = pix
    nz, ny, nx = v.shape
    ys, xs = R['ys'], R['xs']
    xnm, ynm = xs * dx, ys * dy
    cmap = plt.get_cmap(THICKNESS_CMAP).copy(); cmap.set_bad('0.85')
    vmin, vmax = THICKNESS_DISPLAY_RANGE_NM
    rows = sorted(set([len(ys) // 4, len(ys) // 2, (3 * len(ys)) // 4]))
    fs = R.get('fs_lo') is not None

    def xz(ax, j, legend=False):
        y = ys[j]
        img = v[:, max(0, y-2):y+3, :].mean(1)
        ext = [-.5*dx, (nx-.5)*dx, -.5*dz, (nz-.5)*dz]
        draw_section(ax, img, ext, xnm, R['Slo'][j], R['Shi'][j], R['zlo'][j], R['zhi'][j],
                     R['cl'][j], R['ch'][j], R['fs_lo'][j] if fs else None,
                     R['fs_hi'][j] if fs else None, f'XZ at Y = {y*dy:.0f} nm', legend=legend)

    def yz(ax):
        i = len(xs) // 2; x = xs[i]
        img = v[:, :, max(0, x-2):x+3].mean(2)
        ext = [-.5*dy, (ny-.5)*dy, -.5*dz, (nz-.5)*dz]
        draw_section(ax, img, ext, ynm, R['Slo'][:, i], R['Shi'][:, i], R['zlo'][:, i], R['zhi'][:, i],
                     R['cl'][:, i], R['ch'][:, i], R['fs_lo'][:, i] if fs else None,
                     R['fs_hi'][:, i] if fs else None, f'YZ at X = {x*dx:.0f} nm', xlabel='Y (nm)')

    def tmap(ax, fig):
        T = np.where(R['support'], R['T'], np.nan)
        ext = [xnm[0] - STEP_NM/2, xnm[-1] + STEP_NM/2, ynm[0] - STEP_NM/2, ynm[-1] + STEP_NM/2]
        im = ax.imshow(np.ma.masked_invalid(T), origin='lower', cmap=cmap, extent=ext,
                       norm=mcolors.Normalize(vmin, vmax), interpolation='nearest', aspect='equal')
        lb = R['lower_bound'] & R['support']
        if lb.any():
            jj, ii = np.where(lb)
            ax.plot(xnm[ii], ynm[jj], 'x', color='red', ms=3, mew=0.8, label='Lower bound')
            ax.legend(loc='upper right', fontsize=FIG_FONT_SIZE - 2)
        fig.colorbar(im, ax=ax, label='Thickness (nm)', shrink=0.85)
        ax.set_title('Thickness map' + (' (normal)' if NORMAL_CORRECTION else ' (along Z)'))
        ax.set_xlabel('X (nm)'); ax.set_ylabel('Y (nm)')

    def hist(ax):
        vals = R['T'][R['support'] & np.isfinite(R['T'])]
        raw = R['Traw'][np.isfinite(R['Traw'])]
        bins = np.linspace(vmin, vmax, 41)
        if len(raw):
            ax.hist(raw, bins=bins, histtype='step', color='0.4', label='Per patch (raw)')
        if len(vals):
            ax.hist(vals, bins=bins, alpha=0.7, label='Surface fit')
            ax.axvline(np.median(vals), color='k', ls='--', lw=1, label=f'Median {np.median(vals):.0f} nm')
        ax.set_xlabel('Thickness (nm)'); ax.set_ylabel('Patch count')
        ax.set_title(f'Valid patches {int(np.isfinite(R["Traw"]).sum())}/{R["Traw"].size}')
        ax.legend(fontsize=FIG_FONT_SIZE - 2)

    def fscomp(ax):
        if not fs:
            ax.text(0.5, 0.5, f'findsection: {R.get("fs_msg", "not run")}', ha='center', va='center',
                    wrap=True, transform=ax.transAxes, fontsize=FIG_FONT_SIZE - 1)
            ax.set_axis_off(); return
        a, b = R['Tv'], R['fs_T']
        m = np.isfinite(a) & np.isfinite(b) & R['support']
        ax.plot(b[m], a[m], '.', ms=3, alpha=0.6)
        lim = [vmin, vmax]
        ax.plot(lim, lim, 'k--', lw=0.8)
        ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
        ax.set_xlabel('findsection (nm, along Z)'); ax.set_ylabel('This script (nm, along Z)')
        ax.set_title('Per-patch agreement')

    def profiles(ax):
        P, thr = R['P'], R['thr']
        zz = np.arange(P.shape[0]) * dz
        picks = [(len(ys)//2, len(xs)//4), (len(ys)//2, len(xs)//2), (len(ys)//2, (3*len(xs))//4)]
        for k, (j, i) in enumerate(picks):
            line, = ax.plot(P[:, j, i] / R['bg'], zz, lw=1, label=f'x={xnm[i]:.0f}, y={ynm[j]:.0f}')
            if np.isfinite(thr[j, i]):
                ax.axvline(thr[j, i] / R['bg'], color=line.get_color(), ls=':', lw=0.8)
            for zb in (R['zlo'][j, i], R['zhi'][j, i]):
                if np.isfinite(zb):
                    ax.axhline(zb, color=line.get_color(), lw=0.6, alpha=0.6)
        ax.set_xscale('log'); ax.set_xlabel('Feature / background'); ax.set_ylabel('Z (nm)')
        ax.set_title('Example Z profiles'); ax.legend(fontsize=FIG_FONT_SIZE - 2)

    if SAVE_PANELS:
        pdir = out / 'panels'; pdir.mkdir(exist_ok=True)
        for j in rows:
            fig, ax = plt.subplots(figsize=(4, 3)); xz(ax, j, legend=True)
            save_fig(fig, pdir / f'xz_y{int(ys[j]*dy)}nm'); plt.close(fig)
        for fn, nm, sz in ((yz, 'yz_central', (4, 3)), (hist, 'histogram', (3.5, 2.8)),
                           (fscomp, 'findsection_agreement', (3, 3)), (profiles, 'z_profiles', (3.5, 3))):
            fig, ax = plt.subplots(figsize=sz); fn(ax); save_fig(fig, pdir / nm); plt.close(fig)
        fig, ax = plt.subplots(figsize=(4, 3.3)); tmap(ax, fig)
        save_fig(fig, pdir / 'thickness_map'); plt.close(fig)

    if R.get('tuning'):
        j = R['tuning_row']; y = ys[j]
        img = v[:, max(0, y-2):y+3, :].mean(1)
        ext = [-.5*dx, (nx-.5)*dx, -.5*dz, (nz-.5)*dz]
        nt = len(R['tuning'])
        fig, axs = plt.subplots(nt, 1, figsize=(4.5, 1.9 * nt), layout='constrained', squeeze=False)
        lo_, hi_ = np.percentile(img, [2, 98])
        for a, (fr, (tz, med)) in zip(axs[:, 0], sorted(R['tuning'].items())):
            a.imshow(img, cmap='gray', origin='lower', extent=ext, vmin=lo_, vmax=hi_, aspect='equal')
            a.plot(xnm, tz[:, 0], '.-', color='cyan', ms=3, lw=1)
            a.plot(xnm, tz[:, 1], '.-', color='yellow', ms=3, lw=1)
            cur = ' (current)' if abs(fr - BOUNDARY_FRACTION) < 1e-9 else ''
            a.set_title(f'BOUNDARY_FRACTION {fr:g}{cur}: raw median {med:.0f} nm', fontsize=FIG_FONT_SIZE)
            a.set_xticks([]); a.set_yticks([])
        fig.suptitle(f'XZ at Y = {y*dy:.0f} nm, MAX_GAP_NM {MAX_GAP_NM:g}', fontsize=FIG_FONT_SIZE)
        fig.savefig(out / 'tuning_boundary_fraction.png', dpi=min(FIG_DPI, 200)); plt.close(fig)

    fig, ax = plt.subplots(2, 4, figsize=(18, 8), layout='constrained')
    for k, j in enumerate(rows[:3]):
        xz(ax[0, k], j, legend=(k == 0))
    yz(ax[0, 3]); tmap(ax[1, 0], fig); hist(ax[1, 1]); fscomp(ax[1, 2]); profiles(ax[1, 3])
    s = R['row']
    fig.suptitle(f'{name}   median {s.get("median_nm") or float("nan"):.0f} nm   '
                 f'p10-p90 {s.get("p10_nm") or float("nan"):.0f}-{s.get("p90_nm") or float("nan"):.0f} nm   '
                 f'coverage {s.get("fit_coverage", 0):.2f}   lower-bound frac {s.get("lower_bound_fraction", 0):.2f}   '
                 f'status {s["status"]}', fontsize=FIG_FONT_SIZE + 2)
    fig.savefig(out / 'qc.png', dpi=min(FIG_DPI, 150)); plt.close(fig)


# ----------------------------- per tomogram ---------------------------------
def analyse(path, out):
    v, pix, info = load_volume(path)
    dz, dy, dx = pix
    zc = int(round(Z_EDGE_IGNORE_NM / dz))
    if zc > 0:
        v = v[zc:-zc]
    ys, xs = centres(v.shape[1], dy), centres(v.shape[2], dx)
    energy = structure_feature(v)
    P = patch_profiles(energy, ys, xs, pix)
    del energy
    bg = float(np.percentile(P, BACKGROUND_PERCENTILE))
    sh = (len(ys), len(xs))
    zlo, zhi, con, thr = (np.full(sh, np.nan) for _ in range(4))
    cl, ch = np.zeros(sh, bool), np.zeros(sh, bool)
    flags = np.full(sh, '', dtype='U16')
    for j in range(sh[0]):
        for i in range(sh[1]):
            a, b, c, f, l_, h_, t = profile_bounds(P[:, j, i], dz, bg)
            zlo[j, i], zhi[j, i], con[j, i], flags[j, i], cl[j, i], ch[j, i], thr[j, i] = a, b, c, f, l_, h_, t
    zlo_nm, zhi_nm = zlo * dz, zhi * dz
    tuning = {}
    jc = len(ys) // 2
    for fr in TUNING_FRACTIONS:
        res = [profile_bounds(P[:, jc, i], dz, bg, fr) for i in range(len(xs))]
        tz = np.array([[r[0], r[1]] for r in res]) * dz
        tt = []
        for j in range(0, len(ys), max(1, len(ys) // 8)):
            for i in range(0, len(xs), max(1, len(xs) // 8)):
                r = profile_bounds(P[:, j, i], dz, bg, fr)
                tt.append((r[1] - r[0]) * dz)
        tuning[fr] = (tz, float(np.nanmedian(tt)) if np.isfinite(tt).any() else np.nan)
    valid = np.isfinite(zlo_nm)
    Xnm, Ynm = np.meshgrid(xs * dx, ys * dy)
    step_nm = float(np.mean([np.diff(xs * dx).mean() if len(xs) > 1 else STEP_NM,
                             np.diff(ys * dy).mean() if len(ys) > 1 else STEP_NM]))
    zmin, zmax = -0.5 * dz, (v.shape[0] - 0.5) * dz
    Slo, sup_lo, used_lo = fit_surface(zlo_nm, valid, cl, Xnm, Ynm, step_nm)
    Shi, sup_hi, used_hi = fit_surface(zhi_nm, valid, ch, Xnm, Ynm, step_nm)
    Slo, Shi = np.clip(Slo, zmin, zmax), np.clip(Shi, zmin, zmax)
    support = sup_lo & sup_hi & np.isfinite(Slo) & np.isfinite(Shi) & (Shi > Slo)
    flags[valid & ~(used_lo & used_hi)] = 'surface_outlier'
    Tv = Shi - Slo
    cosn = normal_cos(Slo, Shi, step_nm, step_nm) if NORMAL_CORRECTION else np.ones(sh)
    T = Tv * cosn
    s_px = SURFACE_SMOOTH_NM / step_nm
    cfrac = ndi.gaussian_filter((cl | ch).astype(float) * valid, s_px, mode='constant') / \
        np.maximum(ndi.gaussian_filter(valid.astype(float), s_px, mode='constant'), 1e-12)
    lower_bound = (cfrac > 0.5) | (Slo <= zmin + dz) | (Shi >= zmax - dz)
    Traw = np.where(valid, zhi_nm - zlo_nm, np.nan)

    R = dict(v=v, pix=pix, ys=ys, xs=xs, P=P, bg=bg, thr=thr, zlo=zlo_nm, zhi=zhi_nm, cl=cl, ch=ch,
             Slo=np.where(support, Slo, np.nan), Shi=np.where(support, Shi, np.nan), support=support,
             Tv=np.where(support, Tv, np.nan), T=np.where(support, T, np.nan), Traw=Traw,
             lower_bound=lower_bound & support, flags=flags, contrast=con, tuning=tuning, tuning_row=jc)

    # findsection
    if RUN_FINDSECTION:
        if not info['axes_standard']:
            R['fs_msg'] = 'skipped (non-standard MRC axis order)'
        else:
            pts, msg = run_findsection(path, out)
            R['fs_msg'] = msg
            if pts is not None:
                orig = np.array(info['orig_pix_nm'])
                flo, fhi = findsection_to_grid(pts, orig, Xnm, Ynm)
                if flo is not None:
                    flo, fhi = flo - zc * dz, fhi - zc * dz
                    R.update(fs_lo=flo, fs_hi=fhi, fs_T=fhi - flo)
                    np.savetxt(out / 'findsection_points_nm.csv',
                               np.c_[pts[:, 0]*orig[2], pts[:, 1]*orig[1], pts[:, 2]*orig[0] - zc*dz],
                               delimiter=',', header='x_nm,y_nm,z_nm', comments='')
                else:
                    R['fs_msg'] = msg + '; could not split into two surfaces'
    else:
        R['fs_msg'] = 'disabled'
    return R, info


def summarise(R, info, rel):
    T, sup = R['T'], R['support']
    vals = T[sup & np.isfinite(T)]
    valid = np.isfinite(R['Traw'])
    n = T.size
    ys, xs, v = R['ys'], R['xs'], R['v']
    row = dict(tomogram=str(rel), dataset=rel.parts[0] if len(rel.parts) > 1 else '.',
               valid_fraction=float(valid.mean()), fit_coverage=float(sup.mean()), patch_count=int(n),
               censored_patch_fraction=float(np.isin(R['flags'], ['censored_low', 'censored_high', 'censored_both']).mean()),
               lower_bound_fraction=float(R['lower_bound'][sup].mean()) if sup.any() else None,
               analysis_z_nm=float(R['pix'][0]), analysis_xy_nm=float(R['pix'][2]),
               box_z_nm=float(v.shape[0] * R['pix'][0]), background=R['bg'],
               findsection=R.get('fs_msg', ''))
    status = 'ok' if row['fit_coverage'] >= MIN_VALID_FRACTION else 'review'
    if not len(vals):
        status = 'failed'
    row['status'] = status
    row['is_lower_bound'] = bool(row['lower_bound_fraction'] is not None and row['lower_bound_fraction'] > LOWER_BOUND_FRACTION)
    if len(vals):
        p = np.percentile(vals, [10, 25, 50, 75, 90, 95])
        row.update(mean_nm=float(vals.mean()), median_nm=float(p[2]), p10_nm=float(p[0]), p25_nm=float(p[1]),
                   p75_nm=float(p[3]), p90_nm=float(p[4]), p95_nm=float(p[5]), sd_nm=float(vals.std()),
                   max_nm=float(vals.max()))
        tv = R['Tv'][sup & np.isfinite(R['Tv'])]
        row['median_along_z_nm'] = float(np.median(tv))
        raw = R['Traw'][valid]
        row['median_raw_patch_nm'] = float(np.median(raw)) if len(raw) else None
        cy, cx = (v.shape[1] - 1) / 2, (v.shape[2] - 1) / 2
        cen = (np.abs(ys[:, None] - cy) <= v.shape[1] * CENTRAL_FRACTION / 2) & \
              (np.abs(xs[None, :] - cx) <= v.shape[2] * CENTRAL_FRACTION / 2) & sup & np.isfinite(T)
        row['central_median_nm'] = float(np.median(T[cen])) if cen.any() else None
        for t in THRESHOLDS_NM:
            row[f'area_pct_above_{t}nm'] = float(100 * np.mean(vals > t))
    if R.get('fs_T') is not None:
        fT = R['fs_T']; m = np.isfinite(fT)
        row['findsection_median_nm'] = float(np.median(fT[m])) if m.any() else None
        both = m & np.isfinite(R['Tv'])
        if both.sum() >= 3:
            d = R['Tv'][both] - fT[both]
            row['findsection_diff_median_nm'] = float(np.median(d))
            row['findsection_diff_mad_nm'] = float(np.median(np.abs(d - np.median(d))))
            row['findsection_patch_r'] = float(np.corrcoef(R['Tv'][both], fT[both])[0, 1]) if np.std(fT[both]) > 0 else None
    return clean(row)


def write_outputs(R, info, out):
    dz, dy, dx = R['pix']
    ys, xs = R['ys'], R['xs']
    step = (1.0, float(np.diff(ys).mean() * dy) if len(ys) > 1 else STEP_NM,
            float(np.diff(xs).mean() * dx) if len(xs) > 1 else STEP_NM)
    for nm, arr in (('thickness_nm', R['T']), ('thickness_along_z_nm', R['Tv']),
                    ('lower_surface_z_nm', R['Slo']), ('upper_surface_z_nm', R['Shi'])):
        write_mrc(out / f'{nm}.mrc', np.where(np.isfinite(arr), arr, -1).astype(np.float32), step)
    if WRITE_SLAB_MASK in ('analysis', 'original'):
        write_slab_mask(R, info, out)
    j = len(ys) // 2; y = ys[j]
    write_mrc(out / 'central_xz.mrc', R['v'][:, max(0, y-2):y+3, :].mean(1).astype(np.float32), (1.0, dz, dx))
    with (out / 'patches.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['x_nm', 'y_nm', 'lower_z_raw_nm', 'upper_z_raw_nm', 'thickness_raw_nm',
                    'lower_z_fit_nm', 'upper_z_fit_nm', 'thickness_along_z_nm', 'thickness_nm',
                    'lower_bound', 'contrast', 'flag', 'findsection_thickness_nm'])
        fT = R.get('fs_T')
        for jj in range(len(ys)):
            for ii in range(len(xs)):
                w.writerow(clean([xs[ii]*dx, ys[jj]*dy, R['zlo'][jj, ii], R['zhi'][jj, ii], R['Traw'][jj, ii],
                                  R['Slo'][jj, ii], R['Shi'][jj, ii], R['Tv'][jj, ii], R['T'][jj, ii],
                                  bool(R['lower_bound'][jj, ii]), R['contrast'][jj, ii], R['flags'][jj, ii],
                                  fT[jj, ii] if fT is not None else None]))
    return dict(xs_nm=xs*dx, lo_nm=R['Slo'][j], hi_nm=R['Shi'][j], y_nm=float(y*dy))


def write_slab_mask(R, info, out):
    from scipy.interpolate import RegularGridInterpolator
    dz, dy, dx = R['pix']
    ys, xs = R['ys'] * dy, R['xs'] * dx
    lo = fill_nearest(R['Slo']); hi = fill_nearest(R['Shi'])
    if not (np.isfinite(lo).all() and np.isfinite(hi).all()) or len(ys) < 2 or len(xs) < 2:
        return
    sup = R['support'].astype(float)
    if WRITE_SLAB_MASK == 'original':
        oz, oy, ox = info['orig_pix_nm']; shape = info['orig_shape']
        zoff = int(round(Z_EDGE_IGNORE_NM / dz)) * dz
    else:
        oz, oy, ox = dz, dy, dx; shape = R['v'].shape; zoff = 0.0
    yy = np.clip(np.arange(shape[1]) * oy, ys[0], ys[-1])
    xx = np.clip(np.arange(shape[2]) * ox, xs[0], xs[-1])
    Y, X = np.meshgrid(yy, xx, indexing='ij')
    pts = np.stack([Y.ravel(), X.ravel()], 1)
    L = RegularGridInterpolator((ys, xs), lo)(pts).reshape(Y.shape) + zoff
    H = RegularGridInterpolator((ys, xs), hi)(pts).reshape(Y.shape) + zoff
    S = RegularGridInterpolator((ys, xs), sup, method='nearest')(pts).reshape(Y.shape) > 0.5
    mask = np.zeros(shape, np.int8)
    for z in range(shape[0]):
        zn = z * oz
        mask[z] = (zn >= L) & (zn <= H) & S
    write_mrc(out / f'slab_mask_{WRITE_SLAB_MASK}.mrc', mask, (oz, oy, ox))


def process(task):
    path, root, outroot = map(Path, task)
    rel = path.relative_to(root)
    out = outroot / 'per_tomogram' / rel.parent / path.name
    out.mkdir(parents=True, exist_ok=True)
    marker = out / 'summary.json'
    st = path.stat()
    signature = json.loads(json.dumps({'version': SCRIPT_VERSION, 'config': config(),
                                       'size': st.st_size, 'mtime_ns': st.st_mtime_ns}))
    if RESUME and marker.exists():
        try:
            old = json.loads(marker.read_text())
            if old['signature'] == signature and (out / 'qc.png').exists() and (out / 'patches.csv').exists():
                return old['row'], old.get('gallery')
        except Exception:
            pass
    row = {'tomogram': str(rel), 'dataset': rel.parts[0] if len(rel.parts) > 1 else '.', 'status': 'error'}
    try:
        (out / 'error.txt').unlink(missing_ok=True)
        R, info = analyse(path, out)
        row = summarise(R, info, rel)
        R['row'] = row
        gallery = clean(write_outputs(R, info, out))
        tomo_figures(R, out, path.name)
        tmp = marker.with_suffix('.tmp')
        tmp.write_text(json.dumps({'signature': signature, 'row': row, 'gallery': gallery,
                                   'info': clean(info)}, indent=2, allow_nan=False))
        tmp.replace(marker)
        return row, gallery
    except Exception as e:
        row.update(status='error', error=str(e))
        (out / 'error.txt').write_text(traceback.format_exc())
        return row, None


# ----------------------------- dataset level --------------------------------
def read_removed(root):
    if not VISUAL_REMOVED_LIST:
        return None
    p = Path(VISUAL_REMOVED_LIST).expanduser()
    if not p.exists():
        print(f'WARNING: VISUAL_REMOVED_LIST not found: {p}')
        return None
    names = set()
    for line in p.read_text().splitlines():
        s = line.strip()
        if s and not s.startswith('#'):
            names.add(Path(s).name); names.add(Path(s).stem)
    return names


def auc_and_threshold(kept, removed):
    from scipy.stats import mannwhitneyu
    kept, removed = np.asarray(kept), np.asarray(removed)
    if len(kept) < 2 or len(removed) < 2:
        return None
    u, p = mannwhitneyu(removed, kept, alternative='two-sided')
    auc = u / (len(kept) * len(removed))
    cand = np.unique(np.r_[kept, removed])
    best = max(cand, key=lambda t: np.mean(removed >= t) - np.mean(kept >= t))
    return dict(auc=float(auc), mannwhitney_p=float(p), youden_threshold_nm=float(best),
                sensitivity=float(np.mean(removed >= best)), specificity=float(np.mean(kept < best)),
                n_kept=int(len(kept)), n_removed=int(len(removed)))


def hist_bins(y):
    """Bin edges used by the dataset histogram (shared with the workbook)."""
    return np.linspace(min(THRESHOLDS_NM[0] - 150, y.min()), max(y.max(), THRESHOLDS_NM[-1]) + 20, 25)


def bin_index(y, bins):
    """Bin of each value, matching np.histogram / plt.hist (last bin closed)."""
    return np.clip(np.searchsorted(bins, y, side='right') - 1, 0, len(bins) - 2)


def dataset_figures(rows, galleries, out, removed):
    plt = _plt()
    fdir = out / 'dataset_figures'; fdir.mkdir(exist_ok=True)
    good = [r for r in rows if r.get(DATASET_METRIC) is not None]
    if not good:
        return {}
    def is_removed(r):
        return removed is not None and (Path(r['tomogram']).name in removed or Path(r['tomogram']).stem in removed)
    good.sort(key=lambda r: r[DATASET_METRIC])
    y = np.array([r[DATASET_METRIC] for r in good])
    lo = np.array([r.get('p10_nm') if r.get('p10_nm') is not None else np.nan for r in good])
    hi = np.array([r.get('p90_nm') if r.get('p90_nm') is not None else np.nan for r in good])
    rem = np.array([is_removed(r) for r in good])
    lb = np.array([bool(r.get('is_lower_bound')) for r in good])
    stats = {'n_tomograms': len(rows), 'n_measured': len(good), 'metric': DATASET_METRIC,
             'median_of_medians_nm': float(np.median(y)), 'iqr_nm': [float(np.percentile(y, 25)), float(np.percentile(y, 75))]}

    # 1. ranked
    fig, ax = plt.subplots(figsize=(7, 3))
    x = np.arange(len(good))
    for sel, col, lab in ((~rem, 'tab:blue', 'Kept'), (rem, 'tab:red', 'Removed (visual)')):
        if sel.any():
            ax.errorbar(x[sel], y[sel], yerr=[y[sel] - lo[sel], hi[sel] - y[sel]], fmt='o', ms=3, lw=0.6,
                        color=col, ecolor=col, alpha=0.8, label=lab if removed is not None else None)
    if lb.any():
        ax.plot(x[lb], y[lb], '^', mfc='none', mec='k', ms=6, label='Lower bound (box-limited)')
    for t in THRESHOLDS_NM:
        ax.axhline(t, color='0.7', lw=0.5, ls=':')
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel('Tomogram (ranked)'); ax.set_ylabel('Thickness, median (nm)')
    ax.set_title('Per-tomogram apparent thickness (bars: 10th-90th percentile across field)')
    if removed is not None or lb.any():
        ax.legend(fontsize=FIG_FONT_SIZE - 1)
    save_fig(fig, fdir / 'ranked_thickness'); plt.close(fig)

    # 2. histogram
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    bins = hist_bins(y)
    if removed is not None:
        ax.hist([y[~rem], y[rem]], bins=bins, stacked=True, color=['tab:blue', 'tab:red'], label=['Kept', 'Removed'])
        ax.legend(fontsize=FIG_FONT_SIZE - 1)
    else:
        ax.hist(y, bins=bins, color='tab:blue')
    ax.set_xlabel('Thickness, median (nm)'); ax.set_ylabel('Tomograms')
    save_fig(fig, fdir / 'histogram'); plt.close(fig)

    # 3. findsection agreement
    fsr = [r for r in good if r.get('findsection_median_nm') is not None and r.get('median_along_z_nm') is not None]
    if len(fsr) >= 3:
        a = np.array([r['median_along_z_nm'] for r in fsr]); b = np.array([r['findsection_median_nm'] for r in fsr])
        r_ = float(np.corrcoef(a, b)[0, 1]); d = a - b
        stats['findsection'] = dict(n=len(fsr), pearson_r=r_, mean_diff_nm=float(d.mean()),
                                    loa_nm=[float(d.mean() - 1.96 * d.std(ddof=1)), float(d.mean() + 1.96 * d.std(ddof=1))])
        fig, ax = plt.subplots(1, 2, figsize=(7, 3.2), layout='constrained')
        lim = [0, max(a.max(), b.max()) * 1.1]
        ax[0].plot(b, a, 'o', ms=3); ax[0].plot(lim, lim, 'k--', lw=0.8)
        ax[0].set_xlim(lim); ax[0].set_ylim(lim); ax[0].set_aspect('equal')
        ax[0].set_xlabel('findsection median (nm)'); ax[0].set_ylabel('This script median (nm, along Z)')
        ax[0].set_title(f'r = {r_:.2f}, n = {len(fsr)}')
        m = (a + b) / 2
        ax[1].plot(m, d, 'o', ms=3); ax[1].axhline(d.mean(), color='k', lw=0.8)
        for l_ in stats['findsection']['loa_nm']:
            ax[1].axhline(l_, color='k', ls='--', lw=0.6)
        ax[1].set_xlabel('Mean of methods (nm)'); ax[1].set_ylabel('Difference (nm)'); ax[1].set_title('Bland-Altman')
        save_fig(fig, fdir / 'findsection_agreement'); plt.close(fig)

    # 4. kept vs removed
    if removed is not None and rem.any() and (~rem).any():
        res = auc_and_threshold(y[~rem], y[rem])
        if res:
            stats['visual_vs_thickness'] = res
            fig, ax = plt.subplots(figsize=(2.8, 3))
            ax.boxplot([y[~rem], y[rem]], widths=0.5, showfliers=False)
            rng = np.random.default_rng(0)
            for k, sel in enumerate((~rem, rem), 1):
                ax.plot(k + rng.uniform(-0.12, 0.12, sel.sum()), y[sel], 'o', ms=3, alpha=0.7,
                        color='tab:blue' if k == 1 else 'tab:red')
            ax.axhline(res['youden_threshold_nm'], color='0.5', ls='--', lw=0.8)
            ax.set_xticks([1, 2], [f'Kept\n(n={res["n_kept"]})', f'Removed\n(n={res["n_removed"]})'])
            ax.set_ylabel('Thickness, median (nm)')
            ax.set_title(f'AUC {res["auc"]:.2f}, p = {res["mannwhitney_p"]:.1e}')
            save_fig(fig, fdir / 'kept_vs_removed'); plt.close(fig)

    # 5. gallery
    import mrcfile
    gal = [(r, galleries.get(r['tomogram'])) for r in good]
    gal = [(r, g) for r, g in gal if g]
    if gal:
        pick = sorted(set(np.linspace(0, len(gal) - 1, min(GALLERY_N, len(gal))).round().astype(int)))
        fig, axs = plt.subplots(len(pick), 1, figsize=(4, 1.6 * len(pick)), layout='constrained', squeeze=False)
        for ax, k in zip(axs[:, 0], pick):
            r, g = gal[k]
            f = out / 'per_tomogram' / Path(r['tomogram']) / 'central_xz.mrc'
            try:
                with mrcfile.open(f, permissive=True) as m:
                    img = np.asarray(m.data, float).squeeze()
                    dz_, dx_ = float(m.voxel_size.y) / 10, float(m.voxel_size.x) / 10
            except Exception:
                ax.set_axis_off(); continue
            nz_, nx_ = img.shape
            ext = [-.5*dx_, (nx_-.5)*dx_, -.5*dz_, (nz_-.5)*dz_]
            l_, h_ = np.percentile(img, [2, 98])
            ax.imshow(img, cmap='gray', origin='lower', extent=ext, vmin=l_, vmax=h_, aspect='equal')
            xs_ = np.array(g['xs_nm'], float)
            ax.plot(xs_, np.array(g['lo_nm'], float), color='cyan', lw=1)
            ax.plot(xs_, np.array(g['hi_nm'], float), color='yellow', lw=1)
            if SCALE_BAR_NM:
                scale_bar(ax, SCALE_BAR_NM, ext)
            tag = ' (removed)' if is_removed(r) else ''
            ax.set_title(f'{Path(r["tomogram"]).stem}: {r[DATASET_METRIC]:.0f} nm{tag}', fontsize=FIG_FONT_SIZE)
            ax.set_xticks([]); ax.set_yticks([])
        save_fig(fig, fdir / 'xz_gallery'); plt.close(fig)

    # 6. figure data: names behind every bar and point
    bins = hist_bins(y)
    bidx = bin_index(y, bins)
    if LABELLED_FIGURES:
        labelled_figures(plt, fdir, good, y, lo, hi, rem, lb, bins, bidx, removed is not None)
    try:
        export_figure_data(out, rows, good, y, lo, hi, rem, lb, bins, bidx, removed is not None, stats)
    except Exception:
        (out / 'figure_data_error.txt').write_text(traceback.format_exc())
        print('Figure data export failed; see figure_data_error.txt (figures and stats are unaffected)')
    return stats


def labelled_figures(plt, fdir, good, y, lo, hi, rem, lb, bins, bidx, have_removed):
    """Copies of the histogram (bin numbers on bars) and ranked plot (names on x)."""
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    if have_removed:
        ax.hist([y[~rem], y[rem]], bins=bins, stacked=True, color=['tab:blue', 'tab:red'], label=['Kept', 'Removed'])
        ax.legend(fontsize=FIG_FONT_SIZE - 1)
    else:
        ax.hist(y, bins=bins, color='tab:blue')
    counts = np.bincount(bidx, minlength=len(bins) - 1)
    for b, c in enumerate(counts):
        if c:
            ax.text((bins[b] + bins[b + 1]) / 2, c, str(b + 1), ha='center', va='bottom',
                    fontsize=max(4, FIG_FONT_SIZE - 3), color='0.25')
    ax.set_ylim(0, counts.max() * 1.15 + 0.5)
    ax.set_xlabel('Thickness, median (nm)'); ax.set_ylabel('Tomograms')
    ax.set_title('Bar labels = bin number (see workbook)', fontsize=FIG_FONT_SIZE - 1)
    save_fig(fig, fdir / 'histogram_bin_labels'); plt.close(fig)

    n = len(good)
    fig, ax = plt.subplots(figsize=(max(7, 0.09 * n + 1.5), 3.6))
    x = np.arange(n)
    for sel, col, lab in ((~rem, 'tab:blue', 'Kept'), (rem, 'tab:red', 'Removed (visual)')):
        if sel.any():
            ax.errorbar(x[sel], y[sel], yerr=[y[sel] - lo[sel], hi[sel] - y[sel]], fmt='o', ms=2.5, lw=0.5,
                        color=col, ecolor=col, alpha=0.8, label=lab if have_removed else None)
    if lb.any():
        ax.plot(x[lb], y[lb], '^', mfc='none', mec='k', ms=5, label='Lower bound (box-limited)')
    for t in THRESHOLDS_NM:
        ax.axhline(t, color='0.7', lw=0.5, ls=':')
    ax.set_xticks(x, [Path(r['tomogram']).stem for r in good], rotation=90, fontsize=NAME_FONT_SIZE)
    ax.set_xlim(-1, n)
    ax.set_ylabel('Thickness, median (nm)')
    if have_removed or lb.any():
        ax.legend(fontsize=FIG_FONT_SIZE - 1)
    save_fig(fig, fdir / 'ranked_thickness_named'); plt.close(fig)


def export_figure_data(out, rows, good, y, lo, hi, rem, lb, bins, bidx, have_removed, stats):
    """Per-tomogram table (rank, histogram bin) and per-bin membership, as CSV and xlsx."""
    fdir = out / 'dataset_figures'
    tomo_cols = ['rank', 'plot_x', 'tomogram', DATASET_METRIC, 'p10_nm', 'p90_nm', 'hist_bin',
                 'bin_from_nm', 'bin_to_nm', 'is_lower_bound', 'status', 'median_along_z_nm',
                 'central_median_nm', 'fit_coverage', 'findsection_median_nm']
    if have_removed:
        tomo_cols.insert(4, 'visually_removed')
    tomo_rows = []
    for k, r in enumerate(good):
        b = int(bidx[k])
        d = dict(rank=k + 1, plot_x=k, tomogram=r['tomogram'], hist_bin=b + 1,
                 bin_from_nm=float(bins[b]), bin_to_nm=float(bins[b + 1]),
                 is_lower_bound=bool(lb[k]), visually_removed=bool(rem[k]))
        for c in tomo_cols:
            d.setdefault(c, r.get(c))
        d[DATASET_METRIC] = float(y[k])
        tomo_rows.append(d)
    measured = {r['tomogram'] for r in good}
    for r in rows:
        if r['tomogram'] not in measured:
            tomo_rows.append({c: r.get(c) for c in tomo_cols} | {'tomogram': r['tomogram'],
                             'status': r.get('status'), 'hist_bin': None})

    bin_cols = ['hist_bin', 'bin_from_nm', 'bin_to_nm', 'count']
    if have_removed:
        bin_cols += ['kept', 'removed']
    bin_cols += ['lower_bound', 'tomograms']
    bin_rows = []
    for b in range(len(bins) - 1):
        sel = bidx == b
        names = [Path(good[k]['tomogram']).stem for k in np.flatnonzero(sel)]
        d = dict(hist_bin=b + 1, bin_from_nm=float(bins[b]), bin_to_nm=float(bins[b + 1]),
                 count=int(sel.sum()), lower_bound=int((sel & lb).sum()), tomograms=', '.join(names))
        if have_removed:
            d.update(kept=int((sel & ~rem).sum()), removed=int((sel & rem).sum()))
        bin_rows.append(d)

    def write_csv(path, cols, data):
        with path.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
            w.writeheader(); w.writerows(clean(data))
    write_csv(fdir / 'figure_data_tomograms.csv', tomo_cols, tomo_rows)
    write_csv(fdir / 'figure_data_histogram_bins.csv', bin_cols, bin_rows)

    if not WRITE_WORKBOOK:
        return
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, Alignment
    except ImportError:
        print('openpyxl not installed: workbook skipped (CSVs written). pip install openpyxl')
        return
    wb = Workbook()
    ws = wb.active; ws.title = 'README'
    width = float(bins[1] - bins[0])
    notes = [
        ['Tomogram thickness: figure data', ''],
        ['Script', f'tomo_thickness v{RELEASE} (analysis v{SCRIPT_VERSION})'],
        ['Metric plotted', f'{DATASET_METRIC} (apparent thickness, nm; along surface normal: {NORMAL_CORRECTION})'],
        ['Tomograms', f'{len(rows)} total, {len(good)} measured'],
        ['Median of medians (nm)', stats.get('median_of_medians_nm')],
        ['Histogram', f'{len(bins) - 1} bins of {width:.1f} nm from {bins[0]:.1f} to {bins[-1]:.1f} nm; '
                      'each bin includes its lower edge (last bin also its upper edge)'],
        ['Sheet "Tomograms"', 'one row per tomogram, sorted by the plotted metric; rank = position in '
                              'ranked_thickness (plot_x = 0-based x); hist_bin = bar in histogram / histogram_bin_labels'],
        ['Sheet "Histogram_bins"', 'one row per histogram bar with the tomograms in it'],
        ['Lower bound', 'specimen reached the box Z edge over part of the field; true thickness >= value'],
        ['Key parameters', f'BOUNDARY_FRACTION {BOUNDARY_FRACTION}, MAX_GAP_NM {MAX_GAP_NM}, '
                           f'BACKGROUND_PERCENTILE {BACKGROUND_PERCENTILE}, MIN_RUN_NM {MIN_RUN_NM}, '
                           f'PATCH_NM {PATCH_NM}, STEP_NM {STEP_NM}, SURFACE_MODEL {SURFACE_MODEL}, '
                           f'SURFACE_SMOOTH_NM {SURFACE_SMOOTH_NM}, ANALYSIS_PIXEL_NM {ANALYSIS_PIXEL_NM}'],
    ]
    if 'visual_vs_thickness' in stats:
        v_ = stats['visual_vs_thickness']
        notes.append(['Kept vs removed', f'AUC {v_["auc"]:.3f}, Mann-Whitney p {v_["mannwhitney_p"]:.2e}, '
                                         f'Youden threshold {v_["youden_threshold_nm"]:.0f} nm (post hoc)'])
    for rr in notes:
        ws.append(clean(rr))
    ws['A1'].font = Font(bold=True, size=12)
    for c in ws['A'][1:]:
        c.font = Font(bold=True)
    ws.column_dimensions['A'].width = 24; ws.column_dimensions['B'].width = 110
    for c in ws['B']:
        c.alignment = Alignment(wrap_text=True, vertical='top')

    def sheet(title, cols, data, widths):
        sh = wb.create_sheet(title)
        sh.append(cols)
        for d in clean(data):
            sh.append([d.get(c) for c in cols])
        for c in sh[1]:
            c.font = Font(bold=True)
        sh.freeze_panes = 'A2'
        sh.auto_filter.ref = sh.dimensions
        for i, c in enumerate(cols):
            col = sh.cell(1, i + 1).column_letter
            sh.column_dimensions[col].width = widths.get(c, max(10, len(c) + 2))
            if c.endswith('_nm'):
                for cell in sh[col][1:]:
                    cell.number_format = '0.0'
        return sh
    sheet('Tomograms', tomo_cols, tomo_rows, {'tomogram': 38, 'status': 9})
    bs = sheet('Histogram_bins', bin_cols, bin_rows, {'tomograms': 120})
    tcol = bs.cell(1, len(bin_cols)).column_letter
    for cell in bs[tcol][1:]:
        cell.alignment = Alignment(wrap_text=True, vertical='top')
    wb.save(fdir / 'figure_data_workbook.xlsx')


def main():
    root = Path(INPUT_DIR).expanduser().resolve(); out = Path(OUTPUT_DIR).expanduser().resolve()
    if not root.is_dir():
        raise SystemExit(f'Edit INPUT_DIR: {root} does not exist')
    if root == out:
        raise SystemExit('Use a separate output directory')
    out.mkdir(parents=True, exist_ok=True)
    paths = sorted(p for p in root.rglob('*') if p.is_file() and p.suffix.lower() in FILE_SUFFIXES
                   and out not in p.parents and p.parent.name != 'panels')
    paths = [p for p in paths if 'per_tomogram' not in p.parts]
    if not paths:
        raise SystemExit('No volumes found')
    if RUN_FINDSECTION:
        for exe in ('findsection', 'model2point'):
            if shutil.which(exe) is None:
                print(f'WARNING: {exe} not on PATH; findsection comparison will be skipped.')
    print(f'tomo_thickness v{RELEASE} (analysis v{SCRIPT_VERSION}): {len(paths)} volumes, {NUM_WORKERS} workers', flush=True)
    (out / 'run_config.json').write_text(json.dumps(clean({'version': SCRIPT_VERSION, **config()}), indent=2))
    tasks = [(str(p), str(root), str(out)) for p in paths]
    rows, galleries = [], {}
    if DATASET_FIGURES_ONLY:
        for p in paths:
            mk = out / 'per_tomogram' / p.relative_to(root).parent / p.name / 'summary.json'
            try:
                d = json.loads(mk.read_text())
                rows.append(d['row'])
                if d.get('gallery'):
                    galleries[d['row']['tomogram']] = d['gallery']
            except Exception:
                rows.append({'tomogram': str(p.relative_to(root)), 'status': 'not_cached'})
        print(f'DATASET_FIGURES_ONLY: {sum(r.get("status") != "not_cached" for r in rows)}/{len(rows)} cached results loaded')
        tasks = []
    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as pool:
        for i, (row, gal) in enumerate(pool.map(process, tasks), 1):
            rows.append(row)
            if gal:
                galleries[row['tomogram']] = gal
            med = row.get('median_nm')
            print(f'[{i}/{len(tasks)}] {row["tomogram"]}: {row["status"]}, median='
                  f'{"NA" if med is None else f"{med:.0f}"} nm'
                  f'{" (lower bound)" if row.get("is_lower_bound") else ""}', flush=True)
            fields = list(dict.fromkeys(k for r in rows for k in r))
            tmp = out / 'thickness_summary.tmp'
            with tmp.open('w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
            tmp.replace(out / 'thickness_summary.csv')
    if DATASET_FIGURES_ONLY and rows:
        fields = list(dict.fromkeys(k for r in rows for k in r))
        with (out / 'thickness_summary.csv').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
    removed = read_removed(root)
    if removed is not None:
        for r in rows:
            r['visually_removed'] = Path(r['tomogram']).name in removed or Path(r['tomogram']).stem in removed
        fields = list(dict.fromkeys(k for r in rows for k in r))
        with (out / 'thickness_summary.csv').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
    try:
        stats = dataset_figures(rows, galleries, out, removed)
        (out / 'dataset_stats.json').write_text(json.dumps(clean(stats), indent=2))
        print(json.dumps(clean(stats), indent=2))
    except Exception:
        (out / 'dataset_figures_error.txt').write_text(traceback.format_exc())
        print('Dataset figures failed; see dataset_figures_error.txt')
    print('Finished:', out / 'thickness_summary.csv')


if __name__ == '__main__':
    main()

# =============================================================================
# PARAMETER REFERENCE
# -----------------------------------------------------------------------------
# INPUT_DIR / OUTPUT_DIR   Parent of the volumes (searched recursively) and a
#                          separate results folder.
# FILE_SUFFIXES            Volume extensions to include.
# NUM_WORKERS              Tomograms processed in parallel. Each worker holds a
#                          few float32 copies of the binned volume plus one
#                          findsection run. 4-8 is fine with large RAM.
# RESUME                   Skip tomograms whose summary.json matches the file,
#                          script version and analysis parameters. Changing only
#                          figure parameters does not trigger re-analysis, so
#                          per-tomogram figures are not redrawn; set
#                          RESUME=False to redraw them. Dataset figures are
#                          always redrawn.
# VISUAL_REMOVED_LIST      Text file of tomograms you removed by eye (file name
#                          or stem per line). Enables the kept-vs-removed plot,
#                          AUC (0.5 = no relation, 1 = thickness separates them
#                          perfectly) and a Youden-optimal threshold. That
#                          threshold is descriptive/post hoc; report it as such.
#
# ANALYSIS_PIXEL_NM        Target sampling (block average, never upsamples).
#                          Larger = faster, coarser boundaries. 2-3 nm typical.
# PATCH_NM                 Width of the Gaussian XY window (+-2 sigma). Larger =
#                          more stable profiles in sparse ice, less XY detail.
#                          150-300 nm.
# STEP_NM                  Spacing of patch centres. Smaller = denser maps,
#                          slower; does not add independent information below
#                          ~PATCH_NM/4.
# EDGE_MARGIN_NM           Ignore the XY border of the reconstruction.
# Z_EDGE_IGNORE_NM         Crop this much from both Z ends before analysis, if
#                          reconstructions have bright/zero edge slices. Cropped
#                          volume is then the "box" for censoring.
#
# PROFILE_SMOOTH_NM        Gaussian smoothing of each Z profile. Larger = fewer
#                          noise crossings, softer boundaries. 3-8 nm.
# BACKGROUND_PERCENTILE    Background = this percentile of all profile values in
#                          the tomogram. Raise (10-20) if the specimen nearly
#                          fills the box everywhere; lower if there is lots of
#                          empty volume.
# PEAK_PERCENTILE          Per-patch "interior" level. 90-98.
# BOUNDARY_FRACTION        Threshold = background + fraction*(peak-background).
#                          Higher = tighter (thinner) boundaries; lower = picks
#                          up faint surface material (thicker). 0.15-0.35.
#                          Report the value; it shifts absolute thickness, not
#                          the ranking.
# MAX_GAP_NM               The envelope starts at the strongest above-threshold
#                          run (main body of the specimen) and is extended
#                          outward only across gaps up to this size. Smaller =
#                          tighter, ignores faint texture far from the body
#                          (denoiser texture in empty ice/vacuum); larger =
#                          includes loosely attached surface material. -1 =
#                          plain outermost crossing (v2.0 behaviour). 20-50 nm.
# TUNING_FRACTIONS         For each value, the central XZ slice is drawn with the
#                          raw boundaries at that BOUNDARY_FRACTION
#                          (tuning_boundary_fraction.png), plus the median raw
#                          thickness. Use it to choose BOUNDARY_FRACTION by eye
#                          against 3dmod, then set () to disable.
# MIN_RUN_NM               Above-threshold runs shorter than this are ignored
#                          (noise spikes). Raise if isolated blobs in the
#                          background are picked up.
# CENSOR_EDGE_NM           Signal within this distance of the box Z edge marks
#                          that side censored (thickness is a lower bound).
# MIN_CONTRAST             Peak/background below this = no reliable estimate.
#                          Lower (1.2) for weak contrast data; raise (2-3) if
#                          empty regions give spurious estimates.
# MIN_THICKNESS_NM         Reject implausibly thin envelopes.
#
# SURFACE_MODEL            'smooth' (default; robust Gaussian-weighted surface,
#                          follows ice that thickens near specks), 'poly2'
#                          (gently curved), 'plane' (flat slab, e.g. lamellae).
# SURFACE_SMOOTH_NM        Lateral smoothing scale of 'smooth'. Larger = stiffer
#                          surfaces, more rejection of local errors; smaller =
#                          follows local thickening. 100-250 nm.
# SURFACE_MAX_RESIDUAL_NM  Patch boundaries further than this from the fitted
#                          surface are rejected (marked surface_outlier).
# SURFACE_ITERATIONS       Fit/reject cycles.
# SURFACE_MIN_SUPPORT      Fraction of local Gaussian weight that must come from
#                          accepted patches; below it the surface is not
#                          reported (no extrapolation into empty regions).
# NORMAL_CORRECTION        Report thickness along the local slab normal instead
#                          of along Z (removes inflation from slab tilt). Both
#                          are written.
#
# MIN_VALID_FRACTION       Tomogram status 'review' if surface coverage is below.
# LOWER_BOUND_FRACTION     Tomogram flagged is_lower_bound if more than this
#                          fraction of covered area is box-limited.
# CENTRAL_FRACTION         Central region (fraction of X and Y) for
#                          central_median_nm.
# THRESHOLDS_NM            Report % of area thicker than each value.
# DATASET_METRIC           Column used for dataset plots ('median_nm',
#                          'central_median_nm', 'p90_nm', ...).
#
# RUN_FINDSECTION          Run IMOD findsection on the ORIGINAL volume as an
#                          independent estimate (needs findsection and
#                          model2point on PATH).
# FINDSECTION_MODE         'surface' (-surface + -pitch models; full boundary
#                          analysis) or 'highsd' (-high; the cryo-style mode
#                          Cryoposition uses, coarser, outputs a pitch model).
# FINDSECTION_SIZE         -size: box size X,Y,Z in BINNED pixels (required).
#                          Smaller Z box = finer Z boundaries, noisier.
# FINDSECTION_BINNING      -binning X,Y,Z ('' to omit and use the default).
# FINDSECTION_HIGH_SD      -high MADN criterion for 'highsd' mode.
# FINDSECTION_EXTRA_ARGS   Any extra options, e.g. ['-separate'] or
#                          ['-control', '27,0.4'] (see `findsection -help`).
# FINDSECTION_TIMEOUT_S    Kill a findsection run after this many seconds.
#
# WRITE_SLAB_MASK          3D int8 mask (1 inside fitted slab): 'analysis'
#                          (binned, small; open in ChimeraX with voxel size),
#                          'original' (same dims as tomogram, for 3dmod
#                          overlay; ~1 byte/voxel), or 'none'.
# FIG_FORMATS / FIG_DPI    Formats for panels and dataset figures (png, pdf,
#                          svg, tif) and raster DPI (300 standard, 600 for line
#                          art). PDF/SVG keep text editable.
# SAVE_PANELS              Write each per-tomogram panel separately (panels/).
# FIG_FONT_SIZE            Base font size for manuscript panels.
# THICKNESS_DISPLAY_RANGE_NM  Fixed colour/histogram range so maps are
#                          comparable across tomograms.
# THICKNESS_CMAP           Colour map for thickness maps (perceptually uniform).
# SCALE_BAR_NM             Scale bar on sections (0 to disable).
# GALLERY_N                Tomograms in the XZ gallery (spread over the ranked
#                          thickness range).
# DATASET_FIGURES_ONLY     Rebuild only the dataset figures, CSVs and workbook
#                          from cached per_tomogram/*/summary.json (seconds; no
#                          volumes are read). Use after a completed run.
# WRITE_WORKBOOK           Write dataset_figures/figure_data_workbook.xlsx:
#                          README, Tomograms (rank, value, p10/p90, histogram
#                          bin, flags) and Histogram_bins (count and tomogram
#                          names per bar). Same tables as CSV regardless.
# LABELLED_FIGURES         Also write histogram_bin_labels (bin number above each
#                          bar) and ranked_thickness_named (tomogram names on X).
#                          The original histogram/ranked figures are unchanged.
# NAME_FONT_SIZE           Font size of names on ranked_thickness_named. 4-5
#                          suits ~115 tomograms.
#
# OUTPUT FILES (per tomogram, OUTPUT_DIR/per_tomogram/<name>/)
#   thickness_nm.mrc, thickness_along_z_nm.mrc, lower_surface_z_nm.mrc,
#   upper_surface_z_nm.mrc  2D maps on the patch grid (pixel = STEP), -1 = no
#                          estimate.
#   slab_mask_*.mrc        3D mask (if enabled). central_xz.mrc for galleries.
#   patches.csv            Every patch: raw and fitted boundaries, thickness,
#                          flags (ok / censored_* / low_contrast / no_signal /
#                          too_thin / surface_outlier), findsection thickness.
#   panels/*.png|pdf       Individual figure panels. qc.png montage.
#   findsection.log, fs_*.mod, findsection_points_nm.csv
#   summary.json           Cached result (resume).
# =============================================================================