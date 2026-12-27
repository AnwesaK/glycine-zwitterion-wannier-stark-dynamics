import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc
from scipy.stats import linregress

# ==============================================================================
# 1. INPUT FILES & SIMULATION PARAMETERS
# ==============================================================================
IONS_CENTERS_FILE = "ion_cen.xyz"          # CPMD trajectory + Wannier centers (Angstroms)
FREQ_FILE         = "ch2_frequencies.dat"  # 3-column frequency file (mode, time_ps, freq_cm)
BOX_LENGTH_ANG    = 12.42                  # Cubic box length in Angstroms
MAX_LAG_PS        = 3.0                    # Max correlation lag time in picoseconds (ps)
JUMP_THRESHOLD_CM = 150.0                  # Filters out CWT ridge-hopping spikes (>150 cm^-1/step)
XYZ_STRIDE        = 10                     # Subsampling stride to match frequency timestamps
SMOOTH_WINDOW     = 6                      # 6 frames * 12.09 fs = ~73 fs CWT resolution smoothing

# C-D stretching frequency bounds in -CD2- (cm^-1)
F_MIN_CM          = 1950.0
F_MAX_CM          = 2450.0

# 3D Ewald Summation Parameters (Cubic Box)
EWALD_ALPHA       = 3.2 / BOX_LENGTH_ANG   # Screening parameter (~0.2576 Ang^-1)
EWALD_KCUT_INT    = 6                      # Max integer reciprocal lattice index |n| <= 6

# Moving-Block Bootstrap Parameters
N_BOOTSTRAP       = 500                    # Number of bootstrap resamples
BLOCK_SIZE_PS     = 3.0                    # Block length (~3.0 ps) to preserve correlation
RANDOM_SEED       = 42

N_ATOMS   = 199                            # 10 Glycine + 189 D2O atoms
N_WANNIER = 267                            # 15 Glycine + 252 D2O Wannier centers

# 0-based atom indices for Deuterated Glycine Zwitterion (+D3N-CD2-COO-)
IDX_N   = 0
IDX_HN  = [5, 6, 9]
IDX_CA  = 1
IDX_HA  = [7, 8]                           # Alpha deuteriums D7 and D8
IDX_C   = 2
IDX_O1  = 3
IDX_O2  = 4
WATER_START_IDX = 10                       # Indices 10..198 are 63 D2O molecules

water_o_indices = np.arange(10, 73)        # 63 water Oxygens (indices 10..72)
water_h_indices = np.arange(73, 199)       # 126 water Deuteriums (indices 73..198)

# Pseudopotential valence core charges (+Z_val in e)
CORE_CHARGES = np.zeros(N_ATOMS)
CORE_CHARGES[IDX_N]           = +5.0
CORE_CHARGES[IDX_HN]          = +1.0
CORE_CHARGES[IDX_CA]          = +4.0
CORE_CHARGES[IDX_HA]          = +1.0
CORE_CHARGES[IDX_C]           = +4.0
CORE_CHARGES[IDX_O1]          = +6.0
CORE_CHARGES[IDX_O2]          = +6.0
CORE_CHARGES[water_o_indices] = +6.0
CORE_CHARGES[water_h_indices] = +1.0

Q_WANNIER = -2.0                           # Charge per Wannier center (e)
E_ANG2_TO_MV_CM = 1439.9645                # 1 e / Angstrom^2 = 1439.9645 MV/cm
E_ANG_TO_DEBYE = 4.80320425                # 1 e * Angstrom = 4.8032 Debye
CM_PER_MVCM_TO_DEBYE = 1.0 / 16.798        # 1 Debye = 16.798 cm^-1 / (MV/cm)


# ==============================================================================
# 2. DATA LOADERS & ELECTROSTATIC / WANNIER PHYSICS FUNCTIONS
# ==============================================================================
def load_cd2_frequencies(filename):
    """Loads Mode 1 (symmetric) and Mode 2 (antisymmetric) -CD2- time and frequency series."""
    data = np.loadtxt(filename)
    modes = np.unique(data[:, 0]).astype(int)
    if len(modes) < 2:
        raise ValueError(f"Expected at least 2 modes in {filename}, found {modes}.")
    m1 = data[data[:, 0] == modes[0]]
    m2 = data[data[:, 0] == modes[1]]
    n = min(len(m1), len(m2))
    return m1[:n, 1], m1[:n, 2], m2[:n, 2]


def read_ions_centers_xyz(filename, n_atoms, n_wannier):
    """Reads CPMD IONS+CENTERS.xyz (1 header line + coordinate lines)."""
    total_expected = n_atoms + n_wannier
    nuc_list, wc_list = [], []
    with open(filename, 'r') as f:
        while True:
            header = f.readline()
            if not header:
                break
            n_entries = int(header.strip())
            if n_entries != total_expected:
                raise ValueError(f"Expected {total_expected} entries per frame, got {n_entries}.")
            nucs = np.zeros((n_atoms, 3))
            wcs = np.zeros((n_wannier, 3))
            for i in range(n_atoms):
                p = f.readline().split()
                nucs[i] = [float(p[1]), float(p[2]), float(p[3])]
            for j in range(n_wannier):
                p = f.readline().split()
                if not p:
                    return np.array(nuc_list), np.array(wc_list)
                wcs[j] = [float(p[1]), float(p[2]), float(p[3])]
            nuc_list.append(nucs)
            wc_list.append(wcs)
    return np.array(nuc_list), np.array(wc_list)


def apply_mic(vec, box_l):
    """Minimum Image Convention for a cubic periodic box."""
    return vec - box_l * np.round(vec / box_l)


def build_ewald_kvecs(box_l, alpha, kcut_int):
    """Precomputes reciprocal-space wavevectors and Gaussian prefactors for Ewald field."""
    n_range = np.arange(-kcut_int, kcut_int + 1)
    nx, ny, nz = np.meshgrid(n_range, n_range, n_range, indexing='ij')
    n_vecs = np.column_stack([nx.ravel(), ny.ravel(), nz.ravel()])
    n_sq = np.sum(n_vecs**2, axis=1)
    mask = (n_sq > 0) & (n_sq <= kcut_int**2)
    n_vecs = n_vecs[mask]

    k_vecs = (2.0 * np.pi / box_l) * n_vecs
    k_sq = np.sum(k_vecs**2, axis=1)
    vol = box_l**3
    prefactor = (4.0 * np.pi / vol) * np.exp(-k_sq / (4.0 * alpha**2)) / k_sq
    return k_vecs, prefactor[:, None] * k_vecs


def calc_field_ewald(target_pos, positions, charges, box_l, alpha, k_vecs, k_weights):
    """
    Computes exact 3D periodic Coulombic electric field vector (MV/cm) at target_pos
    using Ewald summation (real-space erfc + reciprocal-space structure factor).
    """
    r_vec = apply_mic(target_pos - positions, box_l)
    r_dist = np.linalg.norm(r_vec, axis=1)
    ar = alpha * r_dist
    real_kernel = erfc(ar) / (r_dist**3) + (2.0 * alpha / np.sqrt(np.pi)) * np.exp(-ar**2) / (r_dist**2)
    E_real = np.sum((charges * real_kernel)[:, None] * r_vec, axis=0)

    kr_diff = (target_pos - positions) @ k_vecs.T
    sin_term = charges @ np.sin(kr_diff)
    E_recip = sin_term @ k_weights

    return (E_real + E_recip) * E_ANG2_TO_MV_CM


def clean_wavelet_jumps(freq_series, threshold, f_min=1950.0, f_max=2450.0):
    """Masks 0.0 dropouts, out-of-band artifacts, and CWT ridge-hopping spikes."""
    clean = freq_series.copy()
    in_band = (clean > f_min) & (clean < f_max)
    if np.sum(in_band) < 10:
        raise ValueError(f"Fewer than 10 valid points in [{f_min}, {f_max}] cm^-1. Check F_MIN_CM/F_MAX_CM.")
    idx = np.arange(len(clean))
    clean[~in_band] = np.interp(idx[~in_band], idx[in_band], clean[in_band])
    diffs = np.abs(np.diff(clean, prepend=clean[0]))
    valid_mask = in_band & (diffs < threshold)
    clean[~valid_mask] = np.interp(idx[~valid_mask], idx[valid_mask], clean[valid_mask])
    return clean, valid_mask


def smooth_series(series, window):
    """Applies a uniform moving average matching the CWT time resolution (~73 fs)."""
    if window <= 1:
        return series.copy()
    kernel = np.ones(window) / float(window)
    padded = np.pad(series, (window // 2, window - 1 - window // 2), mode="edge")
    return np.convolve(padded, kernel, mode="valid")


def normalized_acf(series, max_lag):
    """Computes normalized time-autocorrelation function C(t) via zero-padded FFT."""
    dX = series - np.mean(series)
    n = len(dX)
    f_fft = np.fft.rfft(dX, n=2 * n)
    acf = np.fft.irfft(f_fft * np.conjugate(f_fft))[:max_lag]
    acf /= np.arange(n, n - max_lag, -1)
    return acf / acf[0]


def bi_exponential(t, a1, tau1, tau2):
    """Bi-exponential decay in picoseconds (ps)."""
    return a1 * np.exp(-t / tau1) + (1.0 - a1) * np.exp(-t / tau2)


# ==============================================================================
# 3. MOVING-BLOCK BOOTSTRAP UNCERTAINTY ESTIMATORS
# ==============================================================================
def block_bootstrap_acf_fits(series_list, lag_ps, block_len, n_boot, p0, bounds, rng):
    """Moving-block bootstrap for bi-exponential ACF fit parameters."""
    n_frames = len(series_list[0])
    max_lag = len(lag_ps)
    n_blocks = int(np.ceil(n_frames / block_len))
    max_start = n_frames - block_len

    boot_params, boot_curves = [], []
    for _ in range(n_boot):
        starts = rng.integers(0, max_start + 1, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n_frames]
        c_boot = np.mean([normalized_acf(s[idx], max_lag) for s in series_list], axis=0)
        try:
            popt, _ = curve_fit(bi_exponential, lag_ps, c_boot, p0=p0, bounds=bounds, maxfev=5000)
            boot_params.append(popt)
            boot_curves.append(c_boot)
        except RuntimeError:
            continue

    boot_params = np.array(boot_params)
    boot_curves = np.array(boot_curves)
    return {
        "std": np.std(boot_params, axis=0),
        "ci_low": np.percentile(boot_params, 2.5, axis=0),
        "ci_high": np.percentile(boot_params, 97.5, axis=0),
        "curve_std": np.std(boot_curves, axis=0),
    }


def block_bootstrap_regression(x, y, block_len, n_boot, rng, take_abs=True):
    """Moving-block bootstrap for linear regression slope."""
    n = len(x)
    n_blocks = int(np.ceil(n / block_len))
    max_start = n - block_len
    slopes = np.zeros(n_boot)

    for b in range(n_boot):
        starts = rng.integers(0, max_start + 1, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        val = linregress(x[idx], y[idx]).slope
        slopes[b] = abs(val) if take_abs else val

    return np.std(slopes), np.percentile(slopes, 2.5), np.percentile(slopes, 97.5)


# ==============================================================================
# 4. MAIN EXECUTION PIPELINE
# ==============================================================================
if __name__ == "__main__":
    rng = np.random.default_rng(RANDOM_SEED)

    print("Loading -CD2- frequency trajectory...")
    time_ps, freq1_raw, freq2_raw = load_cd2_frequencies(FREQ_FILE)
    dt_ps = np.mean(np.diff(time_ps))
    print(f"Loaded {len(time_ps)} frequency points (0.00 to {time_ps[-1]:.2f} ps, dt = {dt_ps*1000:.2f} fs).")

    freq1, mask1 = clean_wavelet_jumps(freq1_raw, JUMP_THRESHOLD_CM, F_MIN_CM, F_MAX_CM)
    freq2, mask2 = clean_wavelet_jumps(freq2_raw, JUMP_THRESHOLD_CM, F_MIN_CM, F_MAX_CM)

    print("Loading CPMD nuclear + Wannier trajectory...")
    nuc_traj, wc_traj = read_ions_centers_xyz(IONS_CENTERS_FILE, N_ATOMS, N_WANNIER)
    print(f"Loaded {len(nuc_traj)} XYZ frames; subsampling with stride={XYZ_STRIDE}...")
    nuc_traj = nuc_traj[::XYZ_STRIDE]
    wc_traj  = wc_traj[::XYZ_STRIDE]

    n_frames = min(len(time_ps), len(nuc_traj))
    time_ps, freq1, freq2 = time_ps[:n_frames], freq1[:n_frames], freq2[:n_frames]
    mask1, mask2 = mask1[:n_frames], mask2[:n_frames]
    nuc_traj, wc_traj = nuc_traj[:n_frames], wc_traj[:n_frames]
    print(f"Analyzing synchronized overlap: {n_frames} frames (0.00 to {time_ps[-1]:.2f} ps).")

    k_vecs, k_weights = build_ewald_kvecs(BOX_LENGTH_ANG, EWALD_ALPHA, EWALD_KCUT_INT)
    print(f"Initialized 3D Ewald summation (alpha = {EWALD_ALPHA:.4f} Ang^-1, {len(k_vecs)} k-vectors).")

    # ==========================================================================
    # 5. HYDROPHOBIC WANNIER CLOUD POLARIZATION & EWALD STARK NULL-CONTROL
    # ==========================================================================
    water_nuc_indices = list(range(WATER_START_IDX, N_ATOMS))
    poles_nuc_indices = [IDX_N] + IDX_HN + [IDX_C, IDX_O1, IDX_O2]

    # Wannier geometric & electronic observables for C_alpha - D7 and C_alpha - D8
    r_CD1, r_CD2 = np.zeros(n_frames), np.zeros(n_frames)
    d_WC1_par, d_WC2_par = np.zeros(n_frames), np.zeros(n_frames)
    d_WC1_perp, d_WC2_perp = np.zeros(n_frames), np.zeros(n_frames)
    mu_CD1_par, mu_CD2_par = np.zeros(n_frames), np.zeros(n_frames)

    # Ewald external fields at D7 and D8 along C_alpha -> D_k
    F_wat_1, F_wat_2 = np.zeros(n_frames), np.zeros(n_frames)
    F_pol_1, F_pol_2 = np.zeros(n_frames), np.zeros(n_frames)

    for t in range(n_frames):
        nucs = nuc_traj[t]
        wcs  = wc_traj[t]

        # 1. Partition 252 D2O Wannier centers
        diff_wat = apply_mic(wcs[:, None, :] - nucs[water_o_indices][None, :, :], BOX_LENGTH_ANG)
        dist_wat = np.linalg.norm(diff_wat, axis=2)
        wat_wc_indices = np.unique(np.argsort(dist_wat, axis=0)[:4, :].ravel())
        if len(wat_wc_indices) != 252:
            raise ValueError(f"Frame {t}: Expected 252 unique D2O Wannier centers, got {len(wat_wc_indices)}.")

        wc_water_mask = np.zeros(N_WANNIER, dtype=bool)
        wc_water_mask[wat_wc_indices] = True

        # 2. Partition remaining 15 glycine Wannier centers into -ND3+ (4), -COO- (8), and -CD2- (3)
        gly_wc_indices = np.flatnonzero(~wc_water_mask)
        gly_wcs = wcs[gly_wc_indices]

        # 4 closest to N -> -ND3+
        d_N = np.linalg.norm(apply_mic(gly_wcs - nucs[IDX_N], BOX_LENGTH_ANG), axis=1)
        nh3_local = np.argsort(d_N)[:4]

        rem_mask = np.ones(len(gly_wc_indices), dtype=bool)
        rem_mask[nh3_local] = False
        rem_idx = np.flatnonzero(rem_mask)

        # 8 closest to COO- (C, O1, O2) among remaining 11 -> -COO- (3 C-O + 4 O-lone pairs + 1 C-Ca)
        coo_pos = nucs[[IDX_C, IDX_O1, IDX_O2]]
        d_coo = np.min(np.linalg.norm(apply_mic(gly_wcs[rem_idx][:, None, :] - coo_pos[None, :, :], BOX_LENGTH_ANG), axis=2), axis=1)
        coo_local = rem_idx[np.argsort(d_coo)[:8]]
        rem_mask[coo_local] = False

        # Remaining 3 Wannier centers belong to -CD2- (2 C-D bonds + 1 Ca-N bond)
        cd2_local = np.flatnonzero(rem_mask)
        cd2_wcs = gly_wcs[cd2_local]

        # Match the two C-D bonding Wannier centers to D7 (IDX_HA[0]) and D8 (IDX_HA[1])
        d_D7 = np.linalg.norm(apply_mic(cd2_wcs - nucs[IDX_HA[0]], BOX_LENGTH_ANG), axis=1)
        idx_wc_d1 = np.argmin(d_D7)
        d_D8 = np.linalg.norm(apply_mic(cd2_wcs - nucs[IDX_HA[1]], BOX_LENGTH_ANG), axis=1)
        # Ensure distinct Wannier center for D8
        order_d8 = np.argsort(d_D8)
        idx_wc_d2 = order_d8[0] if order_d8[0] != idx_wc_d1 else order_d8[1]

        wc_d1 = cd2_wcs[idx_wc_d1]
        wc_d2 = cd2_wcs[idx_wc_d2]

        # C_alpha -> D7 and C_alpha -> D8 bond vectors
        v1 = apply_mic(nucs[IDX_HA[0]] - nucs[IDX_CA], BOX_LENGTH_ANG)
        r1 = np.linalg.norm(v1)
        u1 = v1 / r1
        r_CD1[t] = r1

        v2 = apply_mic(nucs[IDX_HA[1]] - nucs[IDX_CA], BOX_LENGTH_ANG)
        r2 = np.linalg.norm(v2)
        u2 = v2 / r2
        r_CD2[t] = r2

        # Longitudinal and transverse Wannier positions relative to C_alpha
        wvec1 = apply_mic(wc_d1 - nucs[IDX_CA], BOX_LENGTH_ANG)
        w1_par = np.dot(wvec1, u1)
        w1_perp = np.linalg.norm(wvec1 - w1_par * u1)
        d_WC1_par[t] = w1_par
        d_WC1_perp[t] = w1_perp

        wvec2 = apply_mic(wc_d2 - nucs[IDX_CA], BOX_LENGTH_ANG)
        w2_par = np.dot(wvec2, u2)
        w2_perp = np.linalg.norm(wvec2 - w2_par * u2)
        d_WC2_par[t] = w2_par
        d_WC2_perp[t] = w2_perp

        # Effective C-D bond dipole along C_alpha -> D_k: q_D*(+1)*r_CD + q_WC*(-2)*w_par
        # (Relative to neutral bond center, tracks instantaneous electronic polarization)
        mu_CD1_par[t] = (+1.0 * r1 - 2.0 * w1_par) * E_ANG_TO_DEBYE
        mu_CD2_par[t] = (+1.0 * r2 - 2.0 * w2_par) * E_ANG_TO_DEBYE

        # 3. Ewald external electric fields at D7 and D8 (excluding -CD2- self charges)
        wcs_water = wcs[wc_water_mask]
        pos_wat = np.vstack([nucs[water_nuc_indices], wcs_water])
        q_wat   = np.concatenate([CORE_CHARGES[water_nuc_indices], np.full(len(wcs_water), Q_WANNIER)])

        wcs_poles = np.vstack([gly_wcs[nh3_local], gly_wcs[coo_local]])
        pos_poles = np.vstack([nucs[poles_nuc_indices], wcs_poles])
        q_poles   = np.concatenate([CORE_CHARGES[poles_nuc_indices], np.full(len(wcs_poles), Q_WANNIER)])

        pos_D1 = nucs[IDX_HA[0]]
        pos_D2 = nucs[IDX_HA[1]]

        F_wat_1[t] = np.dot(calc_field_ewald(pos_D1, pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights), u1)
        F_wat_2[t] = np.dot(calc_field_ewald(pos_D2, pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights), u2)
        F_pol_1[t] = np.dot(calc_field_ewald(pos_D1, pos_poles, q_poles, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights), u1)
        F_pol_2[t] = np.dot(calc_field_ewald(pos_D2, pos_poles, q_poles, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights), u2)

    F_tot_1_raw = F_wat_1 + F_pol_1
    F_tot_2_raw = F_wat_2 + F_pol_2

    # Smooth observables to ~73 fs to match CWT temporal resolution
    F_tot_1   = smooth_series(F_tot_1_raw, SMOOTH_WINDOW)
    F_tot_2   = smooth_series(F_tot_2_raw, SMOOTH_WINDOW)
    F_wat_1_s = smooth_series(F_wat_1, SMOOTH_WINDOW)
    F_wat_2_s = smooth_series(F_wat_2, SMOOTH_WINDOW)
    d_WC1_s   = smooth_series(d_WC1_par, SMOOTH_WINDOW)
    d_WC2_s   = smooth_series(d_WC2_par, SMOOTH_WINDOW)
    mu_CD1_s  = smooth_series(mu_CD1_par, SMOOTH_WINDOW)
    mu_CD2_s  = smooth_series(mu_CD2_par, SMOOTH_WINDOW)

    # ==========================================================================
    # 6. FFCF vs. WANNIER POLARIZATION & STARK NULL-CONTROL REGRESSIONS
    # ==========================================================================
    max_lag_frames = min(int(MAX_LAG_PS / dt_ps), n_frames // 2)
    lag_ps = np.arange(max_lag_frames) * dt_ps
    block_len_frames = max(10, int(round(BLOCK_SIZE_PS / dt_ps)))

    C_ffcf  = 0.5 * (normalized_acf(freq1, max_lag_frames)    + normalized_acf(freq2, max_lag_frames))
    C_mu    = 0.5 * (normalized_acf(mu_CD1_s, max_lag_frames) + normalized_acf(mu_CD2_s, max_lag_frames))
    C_F_tot = 0.5 * (normalized_acf(F_tot_1, max_lag_frames)  + normalized_acf(F_tot_2, max_lag_frames))
    C_F_wat = 0.5 * (normalized_acf(F_wat_1_s, max_lag_frames)+ normalized_acf(F_wat_2_s, max_lag_frames))

    p0 = [0.80, 0.06, 1.5]
    bounds = ([0.0, 0.005, 0.1], [1.0, 0.5, 20.0])

    fit_ffcf, _ = curve_fit(bi_exponential, lag_ps, C_ffcf,  p0=p0, bounds=bounds)
    fit_mu, _   = curve_fit(bi_exponential, lag_ps, C_mu,    p0=p0, bounds=bounds)
    fit_ftot, _ = curve_fit(bi_exponential, lag_ps, C_F_tot, p0=p0, bounds=bounds)
    fit_fwat, _ = curve_fit(bi_exponential, lag_ps, C_F_wat, p0=p0, bounds=bounds)

    print(f"Running moving-block bootstrap ({N_BOOTSTRAP} resamples, block = {BLOCK_SIZE_PS:.1f} ps)...")
    err_ffcf = block_bootstrap_acf_fits([freq1, freq2], lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_mu   = block_bootstrap_acf_fits([mu_CD1_s, mu_CD2_s], lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_ftot = block_bootstrap_acf_fits([F_tot_1, F_tot_2], lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_fwat = block_bootstrap_acf_fits([F_wat_1_s, F_wat_2_s], lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)

    # Symmetry-adapted coordinates
    valid_both = mask1 & mask2
    nu_sym  = 0.5 * (freq1 + freq2)[valid_both]
    nu_asym = (freq2 - freq1)[valid_both]

    F_sym   = 0.5 * (F_tot_1 + F_tot_2)[valid_both]
    F_asym  = (F_tot_2 - F_tot_1)[valid_both]

    dWC_sym = 0.5 * (d_WC1_s + d_WC2_s)[valid_both]
    mu_sym  = 0.5 * (mu_CD1_s + mu_CD2_s)[valid_both]

    # 1. Electrostatic Stark Null-Control Regressions
    reg_stark_sym  = linregress(F_sym, nu_sym)
    reg_stark_asym = linregress(F_asym, nu_asym)
    se_st_sym, ci_st_lo, ci_st_hi = block_bootstrap_regression(F_sym, nu_sym, block_len_frames, N_BOOTSTRAP, rng, take_abs=True)

    # 2. Wannier Cloud Compression / Dispersion Polarization Regressions (cm^-1 per mAngstrom)
    dWC_sym_mAng = dWC_sym * 1000.0
    reg_wc_sym   = linregress(dWC_sym_mAng, nu_sym)
    se_wc_sym, ci_wc_lo, ci_wc_hi = block_bootstrap_regression(dWC_sym_mAng, nu_sym, block_len_frames, N_BOOTSTRAP, rng, take_abs=False)

    reg_mu_sym   = linregress(mu_sym, nu_sym)
    se_mu_sym, ci_mu_lo, ci_mu_hi = block_bootstrap_regression(mu_sym, nu_sym, block_len_frames, N_BOOTSTRAP, rng, take_abs=False)

    def fmt_acf(label, fit, err):
        return (f"{label:<32} : a1={fit[0]:.2f}±{err['std'][0]:.2f}, "
                f"tau1={fit[1]*1000:.1f}±{err['std'][1]*1000:.1f} fs, "
                f"tau2={fit[2]:.2f}±{err['std'][2]:.2f} ps "
                f"(95% CI tau2: [{err['ci_low'][2]:.2f}, {err['ci_high'][2]:.2f}] ps)")

    print("\n=========== -CD2- HYDROPHOBIC WANNIER & STARK SUMMARY ===========")
    print(f"Mean Sym / Asym -CD2- Freqs      : {np.mean(freq1):.2f} / {np.mean(freq2):.2f} cm^-1")
    print(f"Mean C_alpha-D Bond Length       : {0.5*(np.mean(r_CD1)+np.mean(r_CD2)):.4f} Ang")
    print(f"Mean C_alpha-WC Parallel Dist    : {0.5*(np.mean(d_WC1_par)+np.mean(d_WC2_par)):.4f} Ang (perp: {0.5*(np.mean(d_WC1_perp)+np.mean(d_WC2_perp)):.4f} Ang)")
    print(f"Mean C-D Bond Dipole (mu_par)    : {0.5*(np.mean(mu_CD1_par)+np.mean(mu_CD2_par)):.3f} D")
    print(f"Mean D2O Shell Field at D7/D8    : {0.5*(np.mean(F_wat_1)+np.mean(F_wat_2)):.2f} MV/cm")
    print(f"Mean Zwitterion Poles Field      : {0.5*(np.mean(F_pol_1)+np.mean(F_pol_2)):.2f} MV/cm")
    print(f"Total Mean Projected Field       : {0.5*(np.mean(F_tot_1)+np.mean(F_tot_2)):.2f} MV/cm")
    print("--------------------------------------------------------------------")
    print(fmt_acf("-CD2- Spectral Diffusion (FFCF)", fit_ffcf, err_ffcf))
    print(fmt_acf("C-D Wannier Dipole ACF C_mu(t)", fit_mu, err_mu))
    print(fmt_acf("Total External Stark Field ACF", fit_ftot, err_ftot))
    print(fmt_acf("D2O Hydrophobic Shell Field ACF", fit_fwat, err_fwat))
    print("--------------------------------------------------------------------")
    print(f"Electrostatic Stark |dmu_sym|    : {abs(reg_stark_sym.slope):.3f} ± {se_st_sym:.3f} cm^-1/(MV/cm) (r = {reg_stark_sym.rvalue:+.3f}, 95% CI: [{ci_st_lo:.3f}, {ci_st_hi:.3f}])")
    print(f"Electrostatic Split |dmu_asym|   : {abs(reg_stark_asym.slope):.3f} cm^-1/(MV/cm) (r = {reg_stark_asym.rvalue:+.3f})")
    print(f"Wannier Compression dnu/dd_WC    : {reg_wc_sym.slope:+.3f} ± {se_wc_sym:.3f} cm^-1/mAng (r = {reg_wc_sym.rvalue:+.3f}, 95% CI: [{ci_wc_lo:+.3f}, {ci_wc_hi:+.3f}])")
    print(f"Bond Dipole Tuning dnu/dmu_CD    : {reg_mu_sym.slope:+.2f} ± {se_mu_sym:.2f} cm^-1/D (r = {reg_mu_sym.rvalue:+.3f}, 95% CI: [{ci_mu_lo:+.2f}, {ci_mu_hi:+.2f}])")

    np.savetxt(
        "cd2_wannier_ffcf_comparison.dat",
        np.column_stack([
            lag_ps,
            C_ffcf, err_ffcf["curve_std"],
            C_mu, err_mu["curve_std"],
            C_F_tot, err_ftot["curve_std"],
            C_F_wat, err_fwat["curve_std"],
        ]),
        header="Lag_ps  C_FFCF  err_FFCF  C_mu_CD  err_mu_CD  C_F_tot  err_F_tot  C_F_D2O  err_F_D2O",
    )
    print("Saved correlation curves + bootstrap error envelopes to 'cd2_wannier_ffcf_comparison.dat'.")
