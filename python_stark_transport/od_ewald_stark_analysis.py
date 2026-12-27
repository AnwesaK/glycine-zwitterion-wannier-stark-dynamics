import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc
from scipy.stats import linregress

# ==============================================================================
# 1. INPUT FILES & SIMULATION PARAMETERS (D2O O-D STRETCHING MODES)
# ==============================================================================
IONS_CENTERS_FILE = "ion_cen.xyz"         # CPMD trajectory + Wannier centers (Angstroms)
FREQ_FILE         = "d2o_frequencies.dat"         # Frequency file: [od_id, time_ps, freq_cm-1] or [time_ps, f1..f126]
BOX_LENGTH_ANG    = 12.42                 # Cubic box length in Angstroms
MAX_LAG_PS        = 3.0                   # Max correlation lag time in picoseconds (ps)
JUMP_THRESHOLD_CM = 150.0                 # Filters out CWT ridge-hopping spikes (>150 cm^-1/step)
F_MIN_CM          = 1900.0                # Lower O-D spectral band bound (cm^-1)
F_MAX_CM          = 2850.0                # Upper O-D spectral band bound (cm^-1)
XYZ_STRIDE        = 10                    # Subsampling stride to match frequency timestamps (500 a.u.)
SMOOTH_WINDOW     = 6                     # 6 frames * 12.09 fs = ~73 fs CWT resolution smoothing

# Ewald Summation Parameters (Cubic Box)
EWALD_ALPHA       = 3.2 / BOX_LENGTH_ANG  # Screening parameter (~0.2576 Ang^-1)
EWALD_KCUT_INT    = 6                     # Max integer reciprocal lattice index |n| <= 6

# Moving-Block Bootstrap Parameters
N_BOOTSTRAP       = 500                   # Number of bootstrap resamples
BLOCK_SIZE_PS     = 3.0                   # Block length (~1.5x tau2) to preserve correlation
RANDOM_SEED       = 42

N_ATOMS   = 199                           # 10 Glycine + 189 D2O atoms
N_WANNIER = 267                           # 15 Glycine + 252 D2O Wannier centers
N_WATERS  = 63                            # 63 D2O molecules -> 126 O-D oscillators

# 0-based atom indices for Glycine Zwitterion (+D3N-CH2-COO-) and D2O
IDX_N   = 0
IDX_HN  = [5, 6, 9]                       # Three ammonium deuteriums (D1, D2, D3)
IDX_CA  = 1
IDX_HA  = [7, 8]
IDX_C   = 2
IDX_O1  = 3
IDX_O2  = 4
WATER_START_IDX = 10                      # Indices 10..198 are 63 D2O molecules

gly_nuc_indices = np.arange(0, 10)        # 10 Glycine nuclei
water_o_indices = np.arange(10, 73)       # 63 water Oxygens (indices 10..72)
water_h_indices = np.arange(73, 199)      # 126 water Deuteriums (indices 73..198)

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

Q_WANNIER = -2.0                          # Charge per Wannier center (e)
E_ANG2_TO_MV_CM = 1439.9645               # 1 e / Angstrom^2 = 1439.9645 MV/cm
CM_PER_MVCM_TO_DEBYE = 1.0 / 16.798       # 1 Debye = 16.798 cm^-1 / (MV/cm)


# ==============================================================================
# 2. DATA LOADERS & ELECTROSTATIC PHYSICS FUNCTIONS
# ==============================================================================
def load_od_frequencies(filename, expected_modes=126):
    """
    Loads O-D frequency trajectories. Supports:
      1) 3-column stacked format: [mode_id, time_ps, freq_cm-1]
      2) Wide matrix format: [time_ps, freq_mode_1, ..., freq_mode_126]
    """
    data = np.loadtxt(filename)
    if data.ndim == 2 and data.shape[1] == 3:
        mode_ids = np.sort(np.unique(data[:, 0]).astype(int))
        mode_series = {}
        time_ref = None
        for mid in mode_ids:
            sub = data[data[:, 0] == mid]
            if time_ref is None:
                time_ref = sub[:, 1]
            elif len(sub) != len(time_ref):
                raise ValueError(f"Mode {mid} length ({len(sub)}) differs from Mode {mode_ids[0]} ({len(time_ref)}).")
            mode_series[mid] = sub[:, 2]
        return time_ref, mode_ids, mode_series

    elif data.ndim == 2 and data.shape[1] >= 2:
        time_ref = data[:, 0]
        n_cols = data.shape[1] - 1
        if n_cols != expected_modes:
            print(f"Warning: Found {n_cols} frequency columns (expected {expected_modes}).")
        mode_ids = np.arange(n_cols)
        mode_series = {mid: data[:, mid + 1] for mid in mode_ids}
        return time_ref, mode_ids, mode_series

    else:
        raise ValueError(f"Unrecognized format in {filename} with shape {data.shape}.")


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


def build_water_topology(nucs_frame0, o_indices, d_indices, box_l):
    """
    Pairs each of the 63 D2O oxygen atoms with its 2 covalently bound deuterium atoms.
    Returns list of (o_idx, d1_idx, d2_idx) ordered consistently with d_indices.
    """
    diff_od = apply_mic(nucs_frame0[d_indices][:, None, :] - nucs_frame0[o_indices][None, :, :], box_l)
    dist_od = np.linalg.norm(diff_od, axis=2)
    owner_o_local = np.argmin(dist_od, axis=1)

    water_molecules = []
    od_pairs = []  # 126 pairs: (water_local_id, o_global_idx, d_global_idx)
    for w_local, o_idx in enumerate(o_indices):
        bound_d = d_indices[owner_o_local == w_local]
        if len(bound_d) != 2:
            raise ValueError(f"Water oxygen {o_idx} matched {len(bound_d)} deuteriums instead of 2.")
        water_molecules.append((o_idx, bound_d[0], bound_d[1]))
        od_pairs.append((w_local, o_idx, bound_d[0]))
        od_pairs.append((w_local, o_idx, bound_d[1]))

    return water_molecules, od_pairs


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


def clean_wavelet_jumps(freq_series, threshold, f_min, f_max):
    """Masks 0.0 dropouts, out-of-band artifacts, and CWT ridge-hopping spikes."""
    clean = freq_series.copy()
    in_band = (clean > f_min) & (clean < f_max)
    idx = np.arange(len(clean))
    if np.any(~in_band):
        clean[~in_band] = np.interp(idx[~in_band], idx[in_band], clean[in_band])
    diffs = np.abs(np.diff(clean, prepend=clean[0]))
    valid_mask = in_band & (diffs < threshold)
    if np.any(~valid_mask):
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
    """
    Performs moving-block bootstrap over contiguous trajectory segments to estimate
    standard errors and 95% confidence intervals on bi-exponential ACF fit parameters.
    """
    n_frames = len(series_list[0])
    max_lag = len(lag_ps)
    n_blocks = int(np.ceil(n_frames / block_len))
    max_start = n_frames - block_len

    boot_params = []
    boot_curves = []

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


def block_bootstrap_regression(x, y, block_len, n_boot, rng):
    """Moving-block bootstrap for pooled Stark tuning slope |d_nu / d_F|."""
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

    print("Loading D2O O-D frequency trajectories...")
    time_ps, mode_ids, raw_freqs = load_od_frequencies(FREQ_FILE, expected_modes=2 * N_WATERS)
    dt_ps = np.mean(np.diff(time_ps))
    n_modes = len(mode_ids)
    print(f"Loaded {len(time_ps)} points across {n_modes} O-D modes (0.00 to {time_ps[-1]:.2f} ps, dt = {dt_ps*1000:.2f} fs).")

    clean_freqs = {}
    clean_masks = {}
    for mid in mode_ids:
        clean_freqs[mid], clean_masks[mid] = clean_wavelet_jumps(
            raw_freqs[mid], JUMP_THRESHOLD_CM, F_MIN_CM, F_MAX_CM
        )

    print("Loading CPMD nuclear + Wannier trajectory...")
    nuc_traj, wc_traj = read_ions_centers_xyz(IONS_CENTERS_FILE, N_ATOMS, N_WANNIER)
    print(f"Loaded {len(nuc_traj)} XYZ frames; subsampling with stride={XYZ_STRIDE}...")
    nuc_traj = nuc_traj[::XYZ_STRIDE]
    wc_traj  = wc_traj[::XYZ_STRIDE]

    n_frames = min(len(time_ps), len(nuc_traj))
    time_ps = time_ps[:n_frames]
    nuc_traj, wc_traj = nuc_traj[:n_frames], wc_traj[:n_frames]
    for mid in mode_ids:
        clean_freqs[mid] = clean_freqs[mid][:n_frames]
        clean_masks[mid] = clean_masks[mid][:n_frames]
    print(f"Analyzing synchronized overlap: {n_frames} frames (0.00 to {time_ps[-1]:.2f} ps).")

    # Build covalent O-D topology (63 water molecules -> 126 O-D oscillators)
    water_molecules, od_pairs = build_water_topology(nuc_traj[0], water_o_indices, water_h_indices, BOX_LENGTH_ANG)
    if len(od_pairs) != n_modes:
        raise ValueError(f"Mismatch: {len(od_pairs)} O-D pairs in XYZ vs {n_modes} modes in {FREQ_FILE}.")

    # Precompute Ewald reciprocal lattice vectors
    k_vecs, k_weights = build_ewald_kvecs(BOX_LENGTH_ANG, EWALD_ALPHA, EWALD_KCUT_INT)
    print(f"Initialized 3D Ewald summation (alpha = {EWALD_ALPHA:.4f} Ang^-1, {len(k_vecs)} k-vectors).")

    # ==========================================================================
    # 5. COMPUTE EWALD-SUMMED WANNIER STARK FIELDS AT ALL 126 O-D SITES
    # ==========================================================================
    # External source groups for each tagged water molecule w (self 3 nuclei + 4 MLWFs excluded):
    #   (A) Remaining 62 D2O molecules (186 nuclei + 248 Wannier centers, net charge = 0)
    #   (B) Zwitterionic Glycine solute (10 nuclei + 15 Wannier centers, net charge = 0)
    F_wat = np.zeros((n_modes, n_frames))   # Solvent-solvent field along O->D
    F_gly = np.zeros((n_modes, n_frames))   # Solute-solvent (Glycine) field along O->D

    for t in range(n_frames):
        nucs = nuc_traj[t]
        wcs  = wc_traj[t]

        # 1. Assign 4 closest Wannier centers to each of the 63 D2O oxygens (252 total)
        diff_wat = apply_mic(wcs[:, None, :] - nucs[water_o_indices][None, :, :], BOX_LENGTH_ANG)
        dist_wat = np.linalg.norm(diff_wat, axis=2)

        nearest4_per_o = np.argsort(dist_wat, axis=0)[:4, :]  # shape (4, 63)
        wat_wc_indices = np.unique(nearest4_per_o.ravel())
        if len(wat_wc_indices) != 252:
            raise ValueError(f"Frame {t}: Expected 252 unique D2O Wannier centers, got {len(wat_wc_indices)}.")

        wc_water_mask = np.zeros(N_WANNIER, dtype=bool)
        wc_water_mask[wat_wc_indices] = True
        gly_wc_indices = np.flatnonzero(~wc_water_mask)  # 15 Glycine Wannier centers

        # Glycine charge source array (constant across all 126 O-D probes at frame t)
        pos_gly = np.vstack([nucs[gly_nuc_indices], wcs[gly_wc_indices]])
        q_gly   = np.concatenate([CORE_CHARGES[gly_nuc_indices], np.full(len(gly_wc_indices), Q_WANNIER)])

        # Evaluate Ewald field at each of the 126 water deuterium sites along O->D
        for m_idx, (w_local, o_idx, d_idx) in enumerate(od_pairs):
            v_od = apply_mic(nucs[d_idx] - nucs[o_idx], BOX_LENGTH_ANG)
            u_od = v_od / np.linalg.norm(v_od)
            pos_d = nucs[d_idx]

            # Exclude tagged water molecule w_local's own 3 nuclei and 4 Wannier centers
            self_nucs = water_molecules[w_local]
            other_wat_nucs = np.setdiff1d(np.arange(WATER_START_IDX, N_ATOMS), self_nucs, assume_unique=True)

            self_wcs = nearest4_per_o[:, w_local]
            other_wat_wcs = np.setdiff1d(wat_wc_indices, self_wcs, assume_unique=True)

            pos_other_wat = np.vstack([nucs[other_wat_nucs], wcs[other_wat_wcs]])
            q_other_wat   = np.concatenate([CORE_CHARGES[other_wat_nucs], np.full(len(other_wat_wcs), Q_WANNIER)])

            E_wat_m = calc_field_ewald(pos_d, pos_other_wat, q_other_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
            E_gly_m = calc_field_ewald(pos_d, pos_gly, q_gly, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)

            F_wat[m_idx, t] = np.dot(E_wat_m, u_od)
            F_gly[m_idx, t] = np.dot(E_gly_m, u_od)

    F_tot_raw = F_wat + F_gly

    # Smooth fields to ~73 fs to match CWT temporal resolution
    F_tot   = np.array([smooth_series(F_tot_raw[m], SMOOTH_WINDOW) for m in range(n_modes)])
    F_wat_s = np.array([smooth_series(F_wat[m], SMOOTH_WINDOW) for m in range(n_modes)])
    F_gly_s = np.array([smooth_series(F_gly[m], SMOOTH_WINDOW) for m in range(n_modes)])

    # ==========================================================================
    # 6. FFCF vs. STARK FIELD ACF & POOLED / INTRAMOLECULAR STARK REGRESSIONS
    # ==========================================================================
    max_lag_frames = min(int(MAX_LAG_PS / dt_ps), n_frames // 2)
    lag_ps = np.arange(max_lag_frames) * dt_ps
    block_len_frames = max(10, int(round(BLOCK_SIZE_PS / dt_ps)))

    freq_list = [clean_freqs[mid] for mid in mode_ids]
    C_ffcf  = np.mean([normalized_acf(f, max_lag_frames) for f in freq_list], axis=0)
    C_F_tot = np.mean([normalized_acf(F_tot[m], max_lag_frames) for m in range(n_modes)], axis=0)
    C_F_wat = np.mean([normalized_acf(F_wat_s[m], max_lag_frames) for m in range(n_modes)], axis=0)
    C_F_gly = np.mean([normalized_acf(F_gly_s[m], max_lag_frames) for m in range(n_modes)], axis=0)

    p0 = [0.80, 0.05, 1.8]
    bounds = ([0.0, 0.005, 0.1], [1.0, 0.5, 20.0])

    fit_ffcf, _ = curve_fit(bi_exponential, lag_ps, C_ffcf,  p0=p0, bounds=bounds)
    fit_ftot, _ = curve_fit(bi_exponential, lag_ps, C_F_tot, p0=p0, bounds=bounds)
    fit_fwat, _ = curve_fit(bi_exponential, lag_ps, C_F_wat, p0=p0, bounds=bounds)
    fit_fgly, _ = curve_fit(bi_exponential, lag_ps, C_F_gly, p0=p0, bounds=bounds)

    print(f"Running moving-block bootstrap ({N_BOOTSTRAP} resamples, block = {BLOCK_SIZE_PS:.1f} ps)...")
    err_ffcf = block_bootstrap_acf_fits(freq_list, lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_ftot = block_bootstrap_acf_fits(list(F_tot), lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_fwat = block_bootstrap_acf_fits(list(F_wat_s), lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)
    err_fgly = block_bootstrap_acf_fits(list(F_gly_s), lag_ps, block_len_frames, N_BOOTSTRAP, p0, bounds, rng)

    # Pooled linear Stark regression across all 126 O-D oscillators (artifact-free frames)
    F_pool  = np.concatenate([F_tot[m][clean_masks[mode_ids[m]]] for m in range(n_modes)])
    nu_pool = np.concatenate([clean_freqs[mode_ids[m]][clean_masks[mode_ids[m]]] for m in range(n_modes)])
    reg_pool = linregress(F_pool, nu_pool)
    se_pool, cip_lo, cip_hi = block_bootstrap_regression(
        F_pool, nu_pool, block_len_frames * 10, N_BOOTSTRAP, rng
    )

    # Intramolecular D2O symmetric vs. antisymmetric splitting regression per water molecule
    nu_sym_list, nu_split_list, F_sym_list, F_asym_list, valid_w_list = [], [], [], [], []
    for w_local in range(N_WATERS):
        m1, m2 = 2 * w_local, 2 * w_local + 1
        mid1, mid2 = mode_ids[m1], mode_ids[m2]
        vmask = clean_masks[mid1] & clean_masks[mid2]
        valid_w_list.append(vmask)

        nu_sym_list.append(0.5 * (clean_freqs[mid1][vmask] + clean_freqs[mid2][vmask]))
        nu_split_list.append(np.abs(clean_freqs[mid1][vmask] - clean_freqs[mid2][vmask]))
        F_sym_list.append(0.5 * (F_tot[m1][vmask] + F_tot[m2][vmask]))
        F_asym_list.append(np.abs(F_tot[m1][vmask] - F_tot[m2][vmask]))

    F_sym_all   = np.concatenate(F_sym_list)
    nu_sym_all  = np.concatenate(nu_sym_list)
    F_asym_all  = np.concatenate(F_asym_list)
    nu_split_all = np.concatenate(nu_split_list)

    reg_sym  = linregress(F_sym_all, nu_sym_all)
    reg_asym = linregress(F_asym_all, nu_split_all)
    se_asym, cia_lo, cia_hi = block_bootstrap_regression(
        F_asym_all, nu_split_all, block_len_frames * 10, N_BOOTSTRAP, rng
    )

    def fmt_acf(label, fit, err):
        return (f"{label:<32} : a1={fit[0]:.2f}±{err['std'][0]:.2f}, "
                f"tau1={fit[1]*1000:.1f}±{err['std'][1]*1000:.1f} fs, "
                f"tau2={fit[2]:.2f}±{err['std'][2]:.2f} ps "
                f"(95% CI tau2: [{err['ci_low'][2]:.2f}, {err['ci_high'][2]:.2f}] ps)")

    all_clean_freqs = np.concatenate(freq_list)
    print("\n=========== D2O O-D EWALD + BOOTSTRAP STARK SUMMARY ===========")
    print(f"Mean O-D Stretch Frequency       : {np.mean(all_clean_freqs):.2f} cm^-1")
    print(f"Mean D2O-D2O Solvent Field (O->D): {np.mean(F_wat):.2f} MV/cm")
    print(f"Mean Glycine Solute Field (O->D) : {np.mean(F_gly):.2f} MV/cm")
    print(f"Total Mean Projected Stark Field : {np.mean(F_tot):.2f} MV/cm")
    print("--------------------------------------------------------------------")
    print(fmt_acf("O-D Spectral Diffusion (FFCF)", fit_ffcf, err_ffcf))
    print(fmt_acf("Total Wannier Stark Field ACF", fit_ftot, err_ftot))
    print(fmt_acf("D2O-D2O Solvent Field ACF", fit_fwat, err_fwat))
    print(fmt_acf("Glycine Solute Field ACF", fit_fgly, err_fgly))
    print("--------------------------------------------------------------------")
    print(f"Pooled O-D Bond |Δμ_OD|          : {abs(reg_pool.slope):.3f} ± {se_pool:.3f} cm^-1/(MV/cm) "
          f"({abs(reg_pool.slope)*CM_PER_MVCM_TO_DEBYE:.3f} D, r = {reg_pool.rvalue:.3f}, 95% CI: [{cip_lo:.3f}, {cip_hi:.3f}])")
    print(f"Water Symmetric |Δμ_sym|         : {abs(reg_sym.slope):.3f} cm^-1/(MV/cm) "
          f"({abs(reg_sym.slope)*CM_PER_MVCM_TO_DEBYE:.3f} D, r = {reg_sym.rvalue:.3f})")
    print(f"Asymmetric Splitting |Δμ_asym|   : {abs(reg_asym.slope):.3f} ± {se_asym:.3f} cm^-1/(MV/cm) "
          f"(r = {reg_asym.rvalue:.3f}, 95% CI: [{cia_lo:.3f}, {cia_hi:.3f}])")

    np.savetxt(
        "od_stark_ffcf_comparison.dat",
        np.column_stack([
            lag_ps,
            C_ffcf, err_ffcf["curve_std"],
            C_F_tot, err_ftot["curve_std"],
            C_F_wat, err_fwat["curve_std"],
            C_F_gly, err_fgly["curve_std"],
        ]),
        header="Lag_ps  C_FFCF  err_FFCF  C_F_tot  err_F_tot  C_F_D2O  err_F_D2O  C_F_Gly  err_F_Gly",
    )
    print("Saved correlation curves + bootstrap error envelopes to 'od_stark_ffcf_comparison.dat'.")
