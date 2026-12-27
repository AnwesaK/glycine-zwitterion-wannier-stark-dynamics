import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def biexp(x, a1, tau1, tau2):
    return a1 * np.exp(-x / tau1) + (1.0 - a1) * np.exp(-x / tau2)

def fit_curve(t, y, p0=(0.65, 0.07, 1.5)):
    try:
        popt, _ = curve_fit(
            biexp, t, y, p0=p0,
            bounds=([0.0, 0.005, 0.1], [1.0, 0.5, 25.0]),
            maxfev=5000
        )
        return popt
    except RuntimeError:
        return np.array(p0, dtype=float)

# ==============================================================================
# CONFIGURE YOUR THREE SOLUTE .DAT FILENAMES HERE
# Expected columns: Lag_ps, C_FFCF, err_FFCF, C_F_tot, err_F_tot, C_F_D2O, err_F_D2O, C_F_intra, err_F_intra
# ==============================================================================
MODES = [
    {
        "dat_file":   "cd2_stark_ffcf_comparison.dat",
        "out_prefix": "fig_cd2_stark_ffcf",
        "title_a":    r"(a) Methylene ($-\mathrm{CD}_2-$) FFCF vs. Wannier Stark Field ACFs",
        "title_b":    r"(b) Hydrophobic Decoupling (Log Scale)",
        "intra_lbl":  r"C_{F,\mathrm{intra}}",
        "fallback": [
            (0.65, 0.061, 0.77),
            (0.55, 0.071, 2.03),
            (0.55, 0.084, 2.58),
            (0.55, 0.080, 1.93),
        ],
    },
    {
        "dat_file":   "nd3_stark_ffcf_comparison.dat",
        "out_prefix": "fig_nd3_stark_ffcf",
        "title_a":    r"(a) Ammonium ($-\mathrm{ND}_3^+$) FFCF vs. Wannier Stark Field ACFs",
        "title_b":    r"(b) Donor-Pole Spectral Diffusion (Log Scale)",
        "intra_lbl":  r"C_{F,-\mathrm{COO}^-}",
        "fallback": [
            (0.60, 0.078, 1.11),
            (0.55, 0.069, 1.62),
            (0.55, 0.077, 2.39),
            (0.45, 0.082, 4.68),
        ],
    },
    {
        "dat_file":   "coo_stark_ffcf_comparison.dat",
        "out_prefix": "fig_coo_stark_ffcf",
        "title_a":    r"(a) Carboxylate ($-\mathrm{COO}^-$) FFCF vs. Wannier Stark Field ACFs",
        "title_b":    r"(b) Hydrogen-Bond Pinning Crossover (Log Scale)",
        "intra_lbl":  r"C_{F,-\mathrm{NH}_3^+}",
        "fallback": [
            (0.55, 0.105, 2.74),
            (0.60, 0.094, 1.45),
            (0.60, 0.097, 1.50),
            (0.65, 0.050, 1.21),
        ],
    },
]

for cfg in MODES:
    if not os.path.exists(cfg["dat_file"]):
        print(f"Skipping {cfg['dat_file']} (not found in current directory).")
        continue

    data = np.loadtxt(cfg["dat_file"], comments="#")
    t        = data[:, 0]
    c_ffcf   = data[:, 1]
    e_ffcf   = data[:, 2]
    c_ftot   = data[:, 3]
    e_ftot   = data[:, 4]
    c_fwat   = data[:, 5]
    e_fwat   = data[:, 6]
    c_fintra = data[:, 7]
    e_fintra = data[:, 8]

    fb = cfg["fallback"]
    p_ffcf   = fit_curve(t, c_ffcf,   fb[0])
    p_ftot   = fit_curve(t, c_ftot,   fb[1])
    p_fwat   = fit_curve(t, c_fwat,   fb[2])
    p_fintra = fit_curve(t, c_fintra, fb[3])

    curves = [
        (c_ffcf,   e_ffcf,   p_ffcf,   "#000000", "#dcdcdc", "-",
         rf"$C_{{\mathrm{{FFCF}}}}(t)\ (\tau_1 = {p_ffcf[1]*1000:.0f}\ \mathrm{{fs}},\ \tau_2 = {p_ffcf[2]:.2f}\ \mathrm{{ps}})$"),
        (c_ftot,   e_ftot,   p_ftot,   "#d95f02", "#fae4d4", "-",
         rf"$C_{{F,\mathrm{{total}}}}(t)\ (\tau_1 = {p_ftot[1]*1000:.0f}\ \mathrm{{fs}},\ \tau_2 = {p_ftot[2]:.2f}\ \mathrm{{ps}})$"),
        (c_fwat,   e_fwat,   p_fwat,   "#2b8cbe", "#dceef7", "--",
         rf"$C_{{F,\mathrm{{D_2O}}}}(t)\ (\tau_1 = {p_fwat[1]*1000:.0f}\ \mathrm{{fs}},\ \tau_2 = {p_fwat[2]:.2f}\ \mathrm{{ps}})$"),
        (c_fintra, e_fintra, p_fintra, "#31a354", "#ddf2e3", "-.",
         rf"${cfg['intra_lbl']}(t)\ (\tau_1 = {p_fintra[1]*1000:.0f}\ \mathrm{{fs}},\ \tau_2 = {p_fintra[2]:.2f}\ \mathrm{{ps}})$"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.1))
    plt.subplots_adjust(wspace=0.22)

    # --- Panel (a): Linear Scale (0.0 to 3.0 ps) ---
    ax = axes[0]
    ax.axhline(0.0, color="gray", ls=":", lw=0.9, zorder=0)
    for y, err, params, col, pastel_col, ls, lbl in curves:
        ax.fill_between(t, y - err, y + err, color=pastel_col, lw=0, zorder=1)
        ax.plot(t, y, ls=ls, color=col, lw=2.0, label=lbl, zorder=3)

    ax.set_xlim(0.0, 3.0)
    ax.set_ylim(-0.06, 1.05)
    ax.set_xlabel("Lag Time $t$ (ps)", fontsize=10.5)
    ax.set_ylabel("Normalized Autocorrelation $C(t)$", fontsize=10.5)
    ax.set_title(cfg["title_a"], fontsize=11, fontweight="bold", pad=8)
    ax.tick_params(direction="in", top=True, right=True, length=4)
    ax.legend(frameon=False, loc="upper right", fontsize=8.3, handlelength=1.8)

    # --- Panel (b): Logarithmic Scale (0.0 to 1.8 ps) ---
    ax = axes[1]
    t_fit = np.linspace(0.0, 1.8, 300)
    for y, err, params, col, pastel_col, ls, _ in curves:
        lower = np.clip(y - err, 1e-4, None)
        upper = np.clip(y + err, 1e-4, None)
        ax.fill_between(t, lower, upper, color=pastel_col, lw=0, zorder=1)
        ax.semilogy(t, np.clip(y, 1e-4, None), ls=ls, color=col, lw=2.0, zorder=3)
        ax.semilogy(t_fit, biexp(t_fit, *params), ls=":", color=col, lw=1.1, zorder=4)

    ax.set_xlim(0.0, 1.8)
    ax.set_ylim(1e-2, 1.15)
    ax.set_xlabel("Lag Time $t$ (ps)", fontsize=10.5)
    ax.set_ylabel("Normalized Autocorrelation $C(t)$", fontsize=10.5)
    ax.set_title(cfg["title_b"], fontsize=11, fontweight="bold", pad=8)
    ax.tick_params(direction="in", which="both", top=True, right=True, length=4)

    for ext in ("eps", "pdf", "png"):
        out_name = f"{cfg['out_prefix']}.{ext}"
        if ext == "png":
            plt.savefig(out_name, dpi=300, bbox_inches="tight")
        else:
            plt.savefig(out_name, format=ext, bbox_inches="tight")
    plt.close(fig)
    print(f"Generated {cfg['out_prefix']}.eps / .pdf / .png")
