import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc
from scipy.stats import linregress

# ==============================================================================
# 1. INPUT FILES & SIMULATION PARAMETERS
# ==============================================================================
IONS_CENTERS_FILE = "ion_cen.xyz"        # CPMD trajectory + Wannier centers (Angstroms)
FREQ_FILE         = "co_frequencies.dat" # 3-column frequency file
BOX_LENGTH_ANG    = 12.42                # Cubic box length in Angstroms
MAX_LAG_PS        = 3.0                  # Max correlation lag time in picoseconds (ps)
JUMP_THRESHOLD_CM = 150.0                # Filters out CWT ridge-hopping spikes (>150 cm^-1/step)
XYZ_STRIDE        = 10                   # Subsampling stride to match frequency timestamps (500 a.u.)
SMOOTH_WINDOW     = 6                    # 6 frames * 12.09 fs = ~73 fs CWT resolution smoothing

# Ewald Summation Parameters (Cubic Box)
EWALD_ALPHA       = 3.2 / BOX_LENGTH_ANG # Screening parameter (~0.2576 Ang^-1)
EWALD_KCUT_INT    = 6                    # Max integer reciprocal lattice index |n| <= 6

# Moving-Block Bootstrap Parameters
N_BOOTSTRAP       = 500                  # Number of bootstrap resamples
BLOCK_SIZE_PS     = 3.0                  # Block length (~1.5x tau2) to preserve correlation
RANDOM_SEED       = 42

N_ATOMS   = 199                          # 10 Glycine + 189 D2O atoms
N_WANNIER = 267                          # 15 Glycine + 252 D2O Wannier centers

# 0-based atom indices for Glycine Zwitterion (+D3N-CH2-COO-)
IDX_N   = 0
IDX_HN  = [5, 6, 9]
IDX_CA  = 1
IDX_HA  = [7, 8]
IDX_C   = 2
IDX_O1  = 3                              # Corresponds to Mode 1 in frequency file
IDX_O2  = 4                              # Corresponds to Mode 2 in frequency file
WATER_START_IDX = 10                     # Indices 10..198 are 63 D2O molecules

water_o_indices = np.arange(10, 73)      # 63 water Oxygens (indices 10..72)
water_h_indices = np.arange(73, 199)     # 126 water Deuteriums (indices 73..198)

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

Q_WANNIER = -2.0                         # Charge per Wannier center (e)
E_ANG2_TO_MV_CM = 1439.9645              # 1 e / Angstrom^2 = 1439.9645 MV/cm
CM_PER_MVCM_TO_DEBYE = 1.0 / 16.798      # 1 Debye = 16.798 cm^-1 / (MV/cm)


# ==============================================================================
# 2. DATA LOADERS & ELECTROSTATIC PHYSICS FUNCTIONS
# ==============================================================================
def load_co_frequencies(filename):
    """Loads Mode 1 and Mode 2 time (ps) and frequency (cm^-1) series."""
    data = np.loadtxt(filename)
    m1 = data[data[:, 0] == 1]
    m2 = data[data[:, 0] == 2]
    if len(m1) != len(m2):
        raise ValueError(f"Mode 1 ({len(m1)}) and Mode 2 ({len(m2)}) have different lengths.")
    return m1[:, 1], m1[:, 2], m2[:, 2]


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

    k_vecs = (2.0 * np.pi / box_l) * n_vecs           # Shape: (N_k, 3)
    k_sq = np.sum(k_vecs**2, axis=1)                  # Shape: (N_k,)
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


def clean_wavelet_jumps(freq_series, threshold, f_min=1200.0, f_max=1800.0):
    """Masks out-of-band dropouts and CWT ridge-hopping jumps cleanly."""
    clean = freq_series.copy()
    in_band = (clean > f_min) & (clean < f_max)
    idx = np.arange(len(clean))
    if np.any(~in_band):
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
def block_bootstrap_acf_fits(series1, series2, lag_ps, block_len, n_boot, p0, bounds, rng):
    """
    Performs moving-block bootstrap over contiguous trajectory segments to estimate
    standard errors and 95% confidence intervals on bi-exponential ACF fit parameters.
    """
    n_frames = len(series1)
    max_lag = len(lag_ps)
    n_blocks = int(np.ceil(n_frames / block_len))
    max_start = n_frames - block_len

    boot_params = []
    boot_curves = []

    for _ in range(n_boot):
        starts = rng.integers(0, max_start + 1, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n_frames]

        c_boot = 0.5 * (normalized_acf(series1[idx], max_lag) + normalized_acf(series2[idx], max_lag))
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


def block_bootstrap_regression(x, y, block_len, n_boot, rng):
    """Moving-block bootstrap for Stark tuning slope |d_nu / d_F|."""
    n = len(x)
    n_blocks = int(np.ceil(n / block_len))
    max_start = n - block_len
    slopes = np.zeros(n_boot)

    for b in range(n_boot):
        starts = rng.integers(0, max_start + 1, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        slopes[b] = abs(linregress(x[idx], y[idx]).slope)

    return np.std(slopes), np.percentile(slopes, 2.5), np.percentile(slopes, 97.5)


# ==============================================================================
# 4. MAIN EXECUTION PIPELINE
# ==============================================================================
if __name__ == "__main__":
    rng = np.random.default_rng(RANDOM_SEED)

    print("Loading C-O frequency trajectory...")
    time_ps, freq1_raw, freq2_raw = load_co_frequencies(FREQ_FILE)
    dt_ps = np.mean(np.diff(time_ps))
    print(f"Loaded {len(time_ps)} frequency points (0.00 to {time_ps[-1]:.2f} ps, dt = {dt_ps*1000:.2f} fs).")

    freq1, mask1 = clean_wavelet_jumps(freq1_raw, JUMP_THRESHOLD_CM)
    freq2, mask2 = clean_wavelet_jumps(freq2_raw, JUMP_THRESHOLD_CM)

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
    # 5. COMPUTE EWALD-SUMMED WANNIER STARK FIELDS AT O1 AND O2 SITES
    # ==========================================================================
    nh3_nuc_indices   = [IDX_N] + IDX_HN
    water_nuc_indices = list(range(WATER_START_IDX, N_ATOMS))

    F_wat_1, F_wat_2 = np.zeros(n_frames), np.zeros(n_frames)
    F_nh3_1, F_nh3_2 = np.zeros(n_frames), np.zeros(n_frames)

    for t in range(n_frames):
        nucs = nuc_traj[t]
        wcs  = wc_traj[t]

        # 1. Assign 4 closest Wannier centers to each of the 63 D2O oxygens (252 total)
        diff_wat = apply_mic(wcs[:, None, :] - nucs[water_o_indices][None, :, :], BOX_LENGTH_ANG)
        dist_wat = np.linalg.norm(diff_wat, axis=2)

        wat_wc_indices = np.unique(np.argsort(dist_wat, axis=0)[:4, :].ravel())
        if len(wat_wc_indices) != 252:
            raise ValueError(f"Frame {t}: Expected 252 unique D2O Wannier centers, got {len(wat_wc_indices)}.")

        wc_water_mask = np.zeros(N_WANNIER, dtype=bool)
        wc_water_mask[wat_wc_indices] = True

        # 2. Assign 4 Wannier centers closest to IDX_N (0) among the remaining 15 glycine centers
        gly_wc_indices = np.flatnonzero(~wc_water_mask)
        diff_nh3 = apply_mic(wcs[gly_wc_indices] - nucs[IDX_N], BOX_LENGTH_ANG)
        nh3_local_idx = np.argsort(np.linalg.norm(diff_nh3, axis=1))[:4]

        wcs_water = wcs[wc_water_mask]
        wcs_nh3   = wcs[gly_wc_indices[nh3_local_idx]]

        pos_wat = np.vstack([nucs[water_nuc_indices], wcs_water])
        q_wat   = np.concatenate([CORE_CHARGES[water_nuc_indices], np.full(len(wcs_water), Q_WANNIER)])

        pos_nh3 = np.vstack([nucs[nh3_nuc_indices], wcs_nh3])
        q_nh3   = np.concatenate([CORE_CHARGES[nh3_nuc_indices], np.full(len(wcs_nh3), Q_WANNIER)])

        # C->O1 and C->O2 unit vectors; evaluate Ewald fields at O1 and O2 nuclei
        v1 = apply_mic(nucs[IDX_O1] - nucs[IDX_C], BOX_LENGTH_ANG)
        u1 = v1 / np.linalg.norm(v1)
        pos_O1 = nucs[IDX_O1]

        v2 = apply_mic(nucs[IDX_O2] - nucs[IDX_C], BOX_LENGTH_ANG)
        u2 = v2 / np.linalg.norm(v2)
        pos_O2 = nucs[IDX_O2]

        E_wat_1 = calc_field_ewald(pos_O1, pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
        E_wat_2 = calc_field_ewald(pos_O2, pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
        E_nh3_1 = calc_field_ewald(pos_O1, pos_nh3, q_nh3, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
        E_nh3_2 = calc_field_ewald(pos_O2, pos_nh3, q_nh3, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)

        F_wat_1[t] = np.dot(E_wat_1, u1)
        F_wat_2[t] = np.dot(E_wat_2, u2)
        F_nh3_1[t] = np.dot(E_nh3_1, u1)
        F_nh3_2[t] = np.dot(E_nh3_2, u2)

    F_tot_1_raw = F_wat_1 + F_nh3_1
    F_tot_2_raw = F_wat_2 + F_nh3_2

    # Smooth fields to ~73 fs to match CWT temporal resolution
    F_tot_1   = smooth_series(F_tot_1_raw, SMOOTH_WINDOW)
    F_tot_2   = smooth_series(F_tot_2_raw, SMOOTH_WINDOW)
    F_wat_1_s = smooth_series(F_wat_1, SMOOTH_WINDOW)
    F_wat_2_s = smooth_series(F_wat_2, SMOOTH_WINDOW)
    F_nh3_1_s = smooth_series(F_nh3_1, SMOOTH_WINDOW)
    F_nh3_2_s = smooth_series(F_nh3_2, SMOOTH_WINDOW)

    # ==========================================================================
    # 6. FFCF vs. STARK FIELD ACF & SYMMETRY-ADAPTED STARK REGRESSIONS
    # ==========================================================================
    max_lag_frames = min(int(MAX_LAG_PS / dt_ps), n_frames // 2)
    lag_ps = np.arange(max_lag_frames) * dt_ps
    block_len_frames = max(10, int(round(BLOCK_SIZE_PS / dt_ps)))

    C_ffcf  = 0.5 * (normalized_acf(freq1, max_lag_frames)     + normalized_acf(freq2, max_lag_frames))
    C_F_tot = 0.5 * (normalized_acf(F_tot_1, max_lag_frames)   + normalized_acf(F_tot_2, max_lag_frames))
    C_F_wat = 0.5 * (normalized_acf(F_wat_1_s, max_lag_frames) + normalized_acf(F_wat_2_s, max_lag_frames))
    C_F_nh3 = 0.5 * (normalized_acf(F_nh3_1_s, max_lag_frames) + normalized_acf(F_nh3_2_s, max_lag_frames))

    p0 = [0.85, 0.06, 2.0]
    bounds = ([0.0, 0.005, 0.1], [1.0, 0.5, 20.0])

    fit_ffcf, _ = curve_fit(bi_exponential, lag_ps, C_ffcf,  p0=p0, bounds=bounds)
    fit_ftot, _ = curve_fit(bi_exponential, lag_ps, C_F_tot, p0=p0, bounds=bounds)
    fit_fwat, _ = curve_fit(bi_exponential, lag_ps, C_F_wat, p0=p0, bounds=bounds)
    fit_fnh3, _ = curve_fit(bi_exponential, lag_ps, C_F_nh3, p0=p0, bounds=bounds)

    print(f"Running moving-block bootstrap ({N_BOOTSTRAP} resamples, block = {BLOCK_SIZE_PS:.1f} ps)...")
    err_ffcf = block_bootstrap_acf_fits(freq1, freq2, lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_ftot = block_bootstrap_acf_fits(F_tot_1, F_tot_2, lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_fwat = block_bootstrap_acf_fits(F_wat_1_s, F_wat_2_s, lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_fnh3 = block_bootstrap_acf_fits(F_nh3_1_s, F_nh3_2_s, lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)

    # Symmetry-adapted coordinates for delocalized carboxylate modes
    valid_both = mask1 & mask2
    nu_sym  = 0.5 * (freq1 + freq2)             # Symmetric centroid frequency
    nu_asym = freq1 - freq2                     # Antisymmetric splitting
    F_sym   = 0.5 * (F_tot_1 + F_tot_2)         # Mean carboxylate field
    F_asym  = F_tot_1 - F_tot_2                 # Field gradient across O1-O2

    # Site-projected & symmetry-adapted linear regressions
    reg_m1   = linregress(F_tot_1[mask1], freq1[mask1])
    reg_m2   = linregress(F_tot_2[mask2], freq2[mask2])
    reg_sym  = linregress(F_sym[valid_both], nu_sym[valid_both])
    reg_asym = linregress(F_asym[valid_both], nu_asym[valid_both])

    # Sign-aligned pooled Stark rate (aligning mode signs before pooling)
    s1_sign = np.sign(reg_m1.slope) if reg_m1.slope != 0 else 1.0
    s2_sign = np.sign(reg_m2.slope) if reg_m2.slope != 0 else 1.0
    dnu_aligned = np.concatenate([
        s1_sign * (freq1 - np.mean(freq1))[mask1],
        s2_sign * (freq2 - np.mean(freq2))[mask2]
    ])
    dF_pooled = np.concatenate([
        (F_tot_1 - np.mean(F_tot_1))[mask1],
        (F_tot_2 - np.mean(F_tot_2))[mask2]
    ])
    reg_comb = linregress(dF_pooled, dnu_aligned)

    # Block-bootstrap uncertainties for Stark tuning slopes
    se_m1, ci1_lo, ci1_hi       = block_bootstrap_regression(F_tot_1[mask1], freq1[mask1], block_len_frames, N_BOOTSTRAP, rng)
    se_m2, ci2_lo, ci2_hi       = block_bootstrap_regression(F_tot_2[mask2], freq2[mask2], block_len_frames, N_BOOTSTRAP, rng)
    se_sym, cis_lo, cis_hi      = block_bootstrap_regression(F_sym[valid_both], nu_sym[valid_both], block_len_frames, N_BOOTSTRAP, rng)
    se_asym, cia_lo, cia_hi     = block_bootstrap_regression(F_asym[valid_both], nu_asym[valid_both], block_len_frames, N_BOOTSTRAP, rng)

    def fmt_acf(label, fit, err):
        return (f"{label:<32} : a1={fit[0]:.2f}±{err['std'][0]:.2f}, "
                f"tau1={fit[1]*1000:.1f}±{err['std'][1]*1000:.1f} fs, "
                f"tau2={fit[2]:.2f}±{err['std'][2]:.2f} ps "
                f"(95% CI tau2: [{err['ci_low'][2]:.2f}, {err['ci_high'][2]:.2f}] ps)")

    print("\n=========== EWALD + BOOTSTRAP STARK VALIDATION SUMMARY ===========")
    print(f"Mean Mode 1 / Mode 2 Frequencies : {np.mean(freq1):.2f} / {np.mean(freq2):.2f} cm^-1")
    print(f"Mean D2O Shell Field (Ewald)     : {0.5*(np.mean(F_wat_1)+np.mean(F_wat_2)):.2f} MV/cm")
    print(f"Mean -NH3+ Salt-Bridge Field     : {0.5*(np.mean(F_nh3_1)+np.mean(F_nh3_2)):.2f} MV/cm")
    print(f"Total Mean Projected Stark Field : {0.5*(np.mean(F_tot_1)+np.mean(F_tot_2)):.2f} MV/cm")
    print("--------------------------------------------------------------------")
    print(fmt_acf("C-O Spectral Diffusion (FFCF)", fit_ffcf, err_ffcf))
    print(fmt_acf("Total Wannier Stark Field ACF", fit_ftot, err_ftot))
    print(fmt_acf("D2O Hydration Shell Field ACF", fit_fwat, err_fwat))
    print(fmt_acf("-NH3+ Salt-Bridge Field ACF", fit_fnh3, err_fnh3))
    print("--------------------------------------------------------------------")
    print(f"Mode 1 Site Stark Rate |Δμ₁|     : {abs(reg_m1.slope):.3f} ± {se_m1:.3f} cm^-1/(MV/cm) (r = {reg_m1.rvalue:+.3f}, 95% CI: [{ci1_lo:.3f}, {ci1_hi:.3f}])")
    print(f"Mode 2 Site Stark Rate |Δμ₂|     : {abs(reg_m2.slope):.3f} ± {se_m2:.3f} cm^-1/(MV/cm) (r = {reg_m2.rvalue:+.3f}, 95% CI: [{ci2_lo:.3f}, {ci2_hi:.3f}])")
    print(f"Sign-Aligned Combined |Δμ|       : {abs(reg_comb.slope):.3f} cm^-1/(MV/cm) ({abs(reg_comb.slope)*CM_PER_MVCM_TO_DEBYE:.3f} D, r = {reg_comb.rvalue:+.3f})")
    print(f"Symmetric Centroid |Δμ_sym|      : {abs(reg_sym.slope):.3f} ± {se_sym:.3f} cm^-1/(MV/cm) (r = {reg_sym.rvalue:+.3f}, 95% CI: [{cis_lo:.3f}, {cis_hi:.3f}])")
    print(f"Antisymmetric Split |Δμ_asym|    : {abs(reg_asym.slope):.3f} ± {se_asym:.3f} cm^-1/(MV/cm) (r = {reg_asym.rvalue:+.3f}, 95% CI: [{cia_lo:.3f}, {cia_hi:.3f}])")

    # Save correlation curves alongside 1-sigma bootstrap envelopes
    np.savetxt(
        "coo_stark_ffcf_comparison.dat",
        np.column_stack([
            lag_ps,
            C_ffcf, err_ffcf["curve_std"],
            C_F_tot, err_ftot["curve_std"],
            C_F_wat, err_fwat["curve_std"],
            C_F_nh3, err_fnh3["curve_std"],
        ]),
        header="Lag_ps  C_FFCF  err_FFCF  C_F_tot  err_F_tot  C_F_D2O  err_F_D2O  C_F_NH3  err_F_NH3",
    )
    print("Saved correlation curves + bootstrap error envelopes to 'coo_stark_ffcf_comparison.dat'.")
