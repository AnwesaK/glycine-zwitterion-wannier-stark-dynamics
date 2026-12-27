import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc

# ==============================================================================
# 1. INPUT FILES & SIMULATION PARAMETERS (Matched to your Stark script)
# ==============================================================================
IONS_CENTERS_FILE = "ion_cen.xyz"        # CPMD trajectory + Wannier centers (Angstroms)
BOX_LENGTH_ANG    = 12.42                # Cubic box length in Angstroms
DT_PS             = 0.01209              # Timestep after XYZ_STRIDE=10 (~12.09 fs = 0.01209 ps)
XYZ_STRIDE        = 10                   # Subsampling stride matching your Stark analysis
MAX_LAG_PS        = 3.0                  # Max correlation lag time in picoseconds (ps)
TEMPERATURE_K     = 300.0                # Simulation temperature in Kelvin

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
IDX_O1  = 3
IDX_O2  = 4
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

# Atomic masses (in amu, Deuterium = 2.014) for Glycine Center of Mass
GLY_MASSES = np.array([
    14.007, # 0: N
    12.011, # 1: CA
    12.011, # 2: C
    15.999, # 3: O1
    15.999, # 4: O2
    2.014,  # 5: HN
    2.014,  # 6: HN
    2.014,  # 7: HA
    2.014,  # 8: HA
    2.014,  # 9: HN
])

Q_WANNIER       = -2.0                   # Charge per Wannier center (e)
E_ANG2_TO_MV_CM = 1439.9645              # 1 e / Angstrom^2 = 1439.9645 MV/cm
MV_CM_TO_EV_ANG = 1e-4                   # 1 MV/cm = 1e-4 V/Angstrom (eV / (e * Angstrom))
DEBYE_TO_E_ANG  = 0.2081943              # 1 Debye = 0.2081943 e * Angstrom
KB_T_EV         = 8.617333e-5 * TEMPERATURE_K


# ==============================================================================
# 2. TRAJECTORY LOADER & EWALD ELECTROSTATICS
# ==============================================================================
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


# ==============================================================================
# 3. CORRELATION, MSD, & BLOCK-BOOTSTRAP FUNCTIONS
# ==============================================================================
def vector_acf(vec_series, max_lag):
    """Computes normalized 3D vector autocorrelation function <dV(0).dV(t)> / <|dV(0)|^2>."""
    dV = vec_series - np.mean(vec_series, axis=0)
    n = len(dV)
    var = np.mean(np.sum(dV**2, axis=1))
    acf = np.zeros(max_lag)
    for dim in range(3):
        f_fft = np.fft.rfft(dV[:, dim], n=2 * n)
        c = np.fft.irfft(f_fft * np.conjugate(f_fft))[:max_lag]
        c /= np.arange(n, n - max_lag, -1)
        acf += c
    return acf / var, var


def scalar_acf(series, max_lag):
    """Computes normalized 1D scalar autocorrelation function."""
    dX = series - np.mean(series)
    n = len(dX)
    f_fft = np.fft.rfft(dX, n=2 * n)
    acf = np.fft.irfft(f_fft * np.conjugate(f_fft))[:max_lag]
    acf /= np.arange(n, n - max_lag, -1)
    return acf / acf[0]


def legendre_orientational_acf(u_vecs, max_lag):
    """Computes P1(t) = <u(0).u(t)> and P2(t) = 0.5*(3*<(u(0).u(t))^2> - 1) via FFT."""
    n = len(u_vecs)
    p1 = np.zeros(max_lag)
    for dim in range(3):
        f = np.fft.rfft(u_vecs[:, dim], n=2 * n)
        p1 += np.fft.irfft(f * np.conjugate(f))[:max_lag]
    p1 /= np.arange(n, n - max_lag, -1)

    # Outer-product tensor components for exact O(N log N) P2(t)
    ux, uy, uz = u_vecs[:, 0], u_vecs[:, 1], u_vecs[:, 2]
    components = [
        (ux * ux, 1.0), (uy * uy, 1.0), (uz * uz, 1.0),
        (ux * uy, 2.0), (ux * uz, 2.0), (uy * uz, 2.0)
    ]
    u_dot_sq = np.zeros(max_lag)
    for comp, weight in components:
        f = np.fft.rfft(comp, n=2 * n)
        u_dot_sq += weight * np.fft.irfft(f * np.conjugate(f))[:max_lag]
    u_dot_sq /= np.arange(n, n - max_lag, -1)
    p2 = 0.5 * (3.0 * u_dot_sq - 1.0)
    return p1, p2


def compute_msd(com_traj, max_lag):
    """Computes 3D Mean Squared Displacement up to max_lag via FFT."""
    n = len(com_traj)
    r2 = np.sum(com_traj**2, axis=1)
    s2 = np.zeros(max_lag)
    for dim in range(3):
        f = np.fft.rfft(com_traj[:, dim], n=2 * n)
        s2 += np.fft.irfft(f * np.conjugate(f))[:max_lag]
    msd = np.zeros(max_lag)
    for m in range(1, max_lag):
        sum_r2 = np.sum(r2[:n - m]) + np.sum(r2[m:])
        msd[m] = (sum_r2 - 2.0 * s2[m]) / (n - m)
    return msd


def single_exp(t, tau):
    return np.exp(-t / tau)


def block_bootstrap_vec_acf(vec_series, lag_ps, block_len, n_boot, rng):
    """Moving-block bootstrap for vector ACF curve uncertainty and correlation time tau."""
    n = len(vec_series)
    max_lag = len(lag_ps)
    n_blocks = int(np.ceil(n / block_len))
    max_start = n - block_len
    boot_curves = np.zeros((n_boot, max_lag))
    boot_taus = np.zeros(n_boot)

    for b in range(n_boot):
        starts = rng.integers(0, max_start + 1, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        c_b, _ = vector_acf(vec_series[idx], max_lag)
        boot_curves[b] = c_b
        boot_taus[b] = np.trapezoid(c_b, lag_ps)

    return np.std(boot_curves, axis=0), np.std(boot_taus), np.percentile(boot_taus, [2.5, 97.5])


# ==============================================================================
# 4. MAIN EXECUTION PIPELINE
# ==============================================================================
if __name__ == "__main__":
    rng = np.random.default_rng(RANDOM_SEED)

    print(f"Loading CPMD nuclear + Wannier trajectory from '{IONS_CENTERS_FILE}'...")
    nuc_traj, wc_traj = read_ions_centers_xyz(IONS_CENTERS_FILE, N_ATOMS, N_WANNIER)
    nuc_traj = nuc_traj[::XYZ_STRIDE]
    wc_traj  = wc_traj[::XYZ_STRIDE]
    n_frames = len(nuc_traj)
    total_time_ps = (n_frames - 1) * DT_PS
    print(f"Analyzing {n_frames} subsampled frames (0.00 to {total_time_ps:.2f} ps, dt = {DT_PS*1000:.2f} fs).")

    k_vecs, k_weights = build_ewald_kvecs(BOX_LENGTH_ANG, EWALD_ALPHA, EWALD_KCUT_INT)
    water_nuc_indices = list(range(WATER_START_IDX, N_ATOMS))

    # Arrays to store time series
    E_wat_O1   = np.zeros((n_frames, 3))
    E_wat_O2   = np.zeros((n_frames, 3))
    E_wat_NH3  = np.zeros((n_frames, 3))
    E_wat_COM  = np.zeros((n_frames, 3))
    F_stark_1  = np.zeros(n_frames)
    F_stark_2  = np.zeros(n_frames)
    u_coo_bis  = np.zeros((n_frames, 3))
    u_dipole   = np.zeros((n_frames, 3))
    mu_gly_D   = np.zeros((n_frames, 3))
    com_unwrap = np.zeros((n_frames, 3))

    prev_com = None
    shift = np.zeros(3)

    for t in range(n_frames):
        nucs = nuc_traj[t]
        wcs  = wc_traj[t]

        # 1. Partition 252 D2O Wannier centers vs 15 Glycine Wannier centers (exact match to Stark script)
        diff_wat = apply_mic(wcs[:, None, :] - nucs[water_o_indices][None, :, :], BOX_LENGTH_ANG)
        dist_wat = np.linalg.norm(diff_wat, axis=2)
        wat_wc_indices = np.unique(np.argsort(dist_wat, axis=0)[:4, :].ravel())
        if len(wat_wc_indices) != 252:
            raise ValueError(f"Frame {t}: Expected 252 unique D2O Wannier centers, got {len(wat_wc_indices)}.")

        wc_water_mask = np.zeros(N_WANNIER, dtype=bool)
        wc_water_mask[wat_wc_indices] = True
        wcs_water = wcs[wc_water_mask]
        wcs_gly   = wcs[~wc_water_mask]

        pos_wat = np.vstack([nucs[water_nuc_indices], wcs_water])
        q_wat   = np.concatenate([CORE_CHARGES[water_nuc_indices], np.full(len(wcs_water), Q_WANNIER)])

        # 2. Reconstruct unbroken Glycine zwitterion & its 15 Wannier centers around IDX_N (0)
        gly_nucs = nucs[:WATER_START_IDX]
        r_N = gly_nucs[IDX_N]
        gly_nucs_intact = r_N + apply_mic(gly_nucs - r_N, BOX_LENGTH_ANG)
        gly_wcs_intact  = r_N + apply_mic(wcs_gly - r_N, BOX_LENGTH_ANG)

        # Glycine Center of Mass (unwrapped for MSD)
        com = np.sum(gly_nucs_intact * GLY_MASSES[:, None], axis=0) / np.sum(GLY_MASSES)
        if prev_com is not None:
            shift += apply_mic(com - prev_com, BOX_LENGTH_ANG)
        else:
            shift = com.copy()
        prev_com = com.copy()
        com_unwrap[t] = shift

        # Instantaneous quantum dipole moment of Glycine zwitterion (in Debye)
        gly_q = CORE_CHARGES[:WATER_START_IDX]
        mu_e_ang = (
            np.sum(gly_q[:, None] * (gly_nucs_intact - com), axis=0)
            + np.sum(Q_WANNIER * (gly_wcs_intact - com), axis=0)
        )
        mu_gly_D[t] = mu_e_ang / DEBYE_TO_E_ANG
        u_dipole[t] = mu_gly_D[t] / np.linalg.norm(mu_gly_D[t])

        # C->O1, C->O2 unit vectors and carboxylate bisector unit vector
        v1 = apply_mic(nucs[IDX_O1] - nucs[IDX_C], BOX_LENGTH_ANG)
        u1 = v1 / np.linalg.norm(v1)
        v2 = apply_mic(nucs[IDX_O2] - nucs[IDX_C], BOX_LENGTH_ANG)
        u2 = v2 / np.linalg.norm(v2)
        bis = u1 + u2
        u_coo_bis[t] = bis / np.linalg.norm(bis)

        # 3. Evaluate 3D Ewald solvent electric fields at O1, O2, N (-NH3+), and COM
        E_wat_O1[t]  = calc_field_ewald(nucs[IDX_O1], pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
        E_wat_O2[t]  = calc_field_ewald(nucs[IDX_O2], pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
        E_wat_NH3[t] = calc_field_ewald(nucs[IDX_N],  pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)
        E_wat_COM[t] = calc_field_ewald(com % BOX_LENGTH_ANG, pos_wat, q_wat, BOX_LENGTH_ANG, EWALD_ALPHA, k_vecs, k_weights)

        # Stark bond-projected D2O fields (matching your Stark script)
        F_stark_1[t] = np.dot(E_wat_O1[t], u1)
        F_stark_2[t] = np.dot(E_wat_O2[t], u2)

    # ==========================================================================
    # 5. COMPUTE FLUCTUATION-DISSIPATION & TRANSPORT METRICS
    # ==========================================================================
    max_lag_frames = min(int(MAX_LAG_PS / DT_PS), n_frames // 2)
    lag_ps = np.arange(max_lag_frames) * DT_PS
    block_len_frames = max(10, int(round(BLOCK_SIZE_PS / DT_PS)))

    # A. Stark Bond-Projected D2O Field ACF (from your Stark observable)
    C_F_stark = 0.5 * (scalar_acf(F_stark_1, max_lag_frames) + scalar_acf(F_stark_2, max_lag_frames))
    tau_stark = np.trapezoid(C_F_stark, lag_ps)

    # B. Translational Dielectric Friction & Diffusion (D_trans)
    E_wat_COO = 0.5 * (E_wat_O1 + E_wat_O2)
    C_E_coo, var_E_coo = vector_acf(E_wat_COO, max_lag_frames)
    C_E_nh3, var_E_nh3 = vector_acf(E_wat_NH3, max_lag_frames)

    # Net fluctuating electrostatic force from D2O on zwitterion poles: F = (+1e)E_NH3 + (-1e)E_COO (eV/Ang)
    F_elec_eV_A = (+1.0 * E_wat_NH3 - 1.0 * E_wat_COO) * MV_CM_TO_EV_ANG
    C_F_trans, var_F_trans = vector_acf(F_elec_eV_A, max_lag_frames)
    # Green-Kubo translational dielectric friction: zeta_trans = (1 / 3 kB T) * integral(<dF(0).dF(t)>)
    zeta_trans_elec = (var_F_trans / (3.0 * KB_T_EV)) * np.trapezoid(C_F_trans, lag_ps)

    # Center-of-mass MSD & Translational Diffusion Coefficient D_trans
    msd_gly = compute_msd(com_unwrap, max_lag_frames)
    fit_i0, fit_i1 = int(0.25 * max_lag_frames), int(0.85 * max_lag_frames)
    slope_msd, _ = np.polyfit(lag_ps[fit_i0:fit_i1], msd_gly[fit_i0:fit_i1], 1)
    D_trans_cm2_s = (slope_msd / 6.0) * 1e-4  # Convert Ang^2/ps -> cm^2/s
    zeta_trans_tot = KB_T_EV / (slope_msd / 6.0)  # Total friction kB*T / D (eV*ps/Ang^2)

    # C. Rotational Dielectric Friction & Reorientation (D_rot, tau_1, tau_2)
    # Instantaneous torque tau_elec = mu_gly x E_wat_COM (converted to eV)
    mu_e_ang_arr = mu_gly_D * DEBYE_TO_E_ANG
    E_com_eV_A   = E_wat_COM * MV_CM_TO_EV_ANG
    torque_eV    = np.cross(mu_e_ang_arr, E_com_eV_A)
    C_torque, var_torque = vector_acf(torque_eV, max_lag_frames)
    zeta_rot_elec = (var_torque / (3.0 * KB_T_EV)) * np.trapezoid(C_torque, lag_ps)

    # Orientational Legendre ACFs P1(t), P2(t) for carboxylate bisector & full dipole
    P1_coo, P2_coo = legendre_orientational_acf(u_coo_bis, max_lag_frames)
    P1_dip, P2_dip = legendre_orientational_acf(u_dipole, max_lag_frames)

    tau1_coo, _ = curve_fit(single_exp, lag_ps, P1_coo, p0=[2.0], bounds=(0.05, 50.0))
    tau2_coo, _ = curve_fit(single_exp, lag_ps, P2_coo, p0=[1.0], bounds=(0.05, 50.0))
    tau1_dip, _ = curve_fit(single_exp, lag_ps, P1_dip, p0=[2.0], bounds=(0.05, 50.0))
    tau2_dip, _ = curve_fit(single_exp, lag_ps, P2_dip, p0=[1.0], bounds=(0.05, 50.0))
    D_rot_ps_inv = 1.0 / (2.0 * tau1_dip[0])

    print(f"Running moving-block bootstrap ({N_BOOTSTRAP} resamples, block = {BLOCK_SIZE_PS:.1f} ps)...")
    err_C_coo, se_tau_coo, ci_tau_coo = block_bootstrap_vec_acf(E_wat_COO, lag_ps, block_len_frames, N_BOOTSTRAP, rng)
    err_C_nh3, se_tau_nh3, ci_tau_nh3 = block_bootstrap_vec_acf(E_wat_NH3, lag_ps, block_len_frames, N_BOOTSTRAP, rng)
    err_C_tor, se_tau_tor, ci_tau_tor = block_bootstrap_vec_acf(torque_eV, lag_ps, block_len_frames, N_BOOTSTRAP, rng)

    # ==========================================================================
    # 6. SUMMARY REPORT & DATA EXPORT
    # ==========================================================================
#    print("
#========= EWALD STARK-TO-TRANSPORT CONNECTION SUMMARY =========")
    print("\n========= EWALD STARK-TO-TRANSPORT CONNECTION SUMMARY =========")
    print(f"Mean Glycine Quantum Dipole      : {np.mean(np.linalg.norm(mu_gly_D, axis=1)):.2f} Debye")
    print(f"Stark Bond-Projected tau_E (D2O) : {tau_stark:.4f} ps")
    print(f"3D Ewald Field tau_E (-COO-)     : {np.trapezoid(C_E_coo, lag_ps):.4f} ± {se_tau_coo:.4f} ps (95% CI: [{ci_tau_coo[0]:.4f}, {ci_tau_coo[1]:.4f}])")
    print(f"3D Ewald Field tau_E (-NH3+)     : {np.trapezoid(C_E_nh3, lag_ps):.4f} ± {se_tau_nh3:.4f} ps (95% CI: [{ci_tau_nh3[0]:.4f}, {ci_tau_nh3[1]:.4f}])")
    print("-----------------------------------------------------------------")
    print(f"Translational D_trans (MSD)      : {D_trans_cm2_s:.3e} cm^2/s")
    print(f"Dielectric Friction zeta_trans   : {zeta_trans_elec:.4f} eV*ps/Ang^2 ({100*zeta_trans_elec/zeta_trans_tot:.1f}% of total friction)")
    print("-----------------------------------------------------------------")
    print(f"Carboxylate Reorientation        : tau_1 = {tau1_coo[0]:.2f} ps, tau_2 = {tau2_coo[0]:.2f} ps (ratio = {tau1_coo[0]/tau2_coo[0]:.2f})")
    print(f"Full Dipole Reorientation        : tau_1 = {tau1_dip[0]:.2f} ps, tau_2 = {tau2_dip[0]:.2f} ps (D_rot = {D_rot_ps_inv:.4f} ps^-1)")
    print(f"Torque Correlation Time tau_torq : {np.trapezoid(C_torque, lag_ps):.4f} ± {se_tau_tor:.4f} ps (95% CI: [{ci_tau_tor[0]:.4f}, {ci_tau_tor[1]:.4f}])")
    print(f"Rotational Dielectric Friction   : {zeta_rot_elec:.4f} eV*ps")

    out_cols = np.column_stack([
        lag_ps,
        C_F_stark,
        C_E_coo, err_C_coo,
        C_E_nh3, err_C_nh3,
        C_torque, err_C_tor,
        P1_coo, P2_coo,
        P1_dip, P2_dip,
        msd_gly,
    ])
    header = (
        "Lag_ps  C_F_Stark_D2O  C_E_COO  err_E_COO  C_E_NH3  err_E_NH3  "
        "C_Torque  err_Torque  P1_COO  P2_COO  P1_Dipole  P2_Dipole  MSD_Gly_A2"
    )
    np.savetxt("ewald_stark_transport_correlations.dat", out_cols, header=header, fmt="%.6e")
    print("Saved all Ewald correlation curves & bootstrap errors to 'ewald_stark_transport_correlations.dat'.")
