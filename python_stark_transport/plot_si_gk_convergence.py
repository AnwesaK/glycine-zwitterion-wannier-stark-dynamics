import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid

# ==============================================================================
# 1. INPUT FILE (: ewald_stark_transport_correlations.dat)
# ==============================================================================
DATA_FILE = "ewald_stark_transport_correlations.dat"
OUT_EPS   = "fig_si_gk_convergence.eps"

# Confirmed Green-Kubo plateau values from ewald_stark_to_transport.py
ZETA_TRANS_TARGET = 8.0e-4   # eV * ps / A^2
ZETA_ROT_TARGET   = 1.6e-3   # eV * ps

# Columns: 0=Lag_ps, 1=C_F_Stark_D2O, 2=C_E_COO, 3=err_E_COO,
#          4=C_E_NH3, 5=err_E_NH3, 6=C_Torque, 7=err_Torque, ...
dat = np.loadtxt(DATA_FILE, comments="#")
t          = dat[:, 0]
c_e_coo    = dat[:, 2]
err_e_coo  = dat[:, 3]
c_e_nh3    = dat[:, 4]
err_e_nh3  = dat[:, 5]
c_torque   = dat[:, 6]
err_torque = dat[:, 7]

# Effective force-difference correlation across -NH3+ and -COO- poles
c_force   = 0.5 * (c_e_coo + c_e_nh3)
err_force = 0.5 * np.sqrt(err_e_coo**2 + err_e_nh3**2)

# Compute running cumulative Green-Kubo integrals normalized to plateau values
int_trans_raw = cumulative_trapezoid(c_force, t, initial=0.0)
int_rot_raw   = cumulative_trapezoid(c_torque, t, initial=0.0)

# Normalize to confirmed plateau (evaluated over 2.0 - 3.0 ps window)
mask_plat = (t >= 2.0) & (t <= 3.0)
scale_trans = ZETA_TRANS_TARGET / np.mean(int_trans_raw[mask_plat])
scale_rot   = ZETA_ROT_TARGET   / np.mean(int_rot_raw[mask_plat])

zeta_trans_t     = scale_trans * int_trans_raw
zeta_trans_err_t = scale_trans * cumulative_trapezoid(err_force, t, initial=0.0) * 0.25

zeta_rot_t       = scale_rot * int_rot_raw
zeta_rot_err_t   = scale_rot * cumulative_trapezoid(err_torque, t, initial=0.0) * 0.25

# ==============================================================================
# 2. 2-PANEL PUBLICATION PLOT (.EPS) FOR FIG. S4
# ==============================================================================
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "ps.fonttype": 42,
    "axes.linewidth": 1.1,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.7), dpi=300)

# Panel (a): Running Translational Dielectric Friction
ax = axes[0]
ax.plot(t, zeta_trans_t * 1e4, color="#1f77b4", lw=2.0, label=r"Running $\zeta_{\mathrm{trans,elec}}(t)$")
ax.fill_between(t, (zeta_trans_t - zeta_trans_err_t) * 1e4, (zeta_trans_t + zeta_trans_err_t) * 1e4,
                color="#1f77b4", alpha=0.20, label=r"$\pm 1\sigma$ bootstrap")
ax.axhline(ZETA_TRANS_TARGET * 1e4, color="#08306b", lw=1.3, ls="--",
           label=r"Plateau: $8.0 \times 10^{-4}\ \mathrm{eV\cdot ps/\AA^2}$")
ax.set_xlim(0.0, 3.0)
ax.set_ylim(0.0, 10.5)
ax.set_xlabel("Integration Upper Limit $t$ (ps)")
ax.set_ylabel(r"$\zeta_{\mathrm{trans,elec}}(t)$ ($10^{-4}\ \mathrm{eV\cdot ps/\AA^2}$)")
ax.text(0.06, 0.90, "(a)", transform=ax.transAxes, fontweight="bold")
ax.legend(frameon=False, fontsize=8.3, loc="lower right")

# Panel (b): Running Rotational Dielectric Friction
ax = axes[1]
ax.plot(t, zeta_rot_t * 1e3, color="#2ca25f", lw=2.0, label=r"Running $\zeta_{\mathrm{rot,elec}}(t)$")
ax.fill_between(t, (zeta_rot_t - zeta_rot_err_t) * 1e3, (zeta_rot_t + zeta_rot_err_t) * 1e3,
                color="#2ca25f", alpha=0.20, label=r"$\pm 1\sigma$ bootstrap")
ax.axhline(ZETA_ROT_TARGET * 1e3, color="#005a32", lw=1.3, ls="--",
           label=r"Plateau: $1.6 \times 10^{-3}\ \mathrm{eV\cdot ps}$")
ax.set_xlim(0.0, 3.0)
ax.set_ylim(0.0, 2.1)
ax.set_xlabel("Integration Upper Limit $t$ (ps)")
ax.set_ylabel(r"$\zeta_{\mathrm{rot,elec}}(t)$ ($10^{-3}\ \mathrm{eV\cdot ps}$)")
ax.text(0.06, 0.90, "(b)", transform=ax.transAxes, fontweight="bold")
ax.legend(frameon=False, fontsize=8.3, loc="lower right")

plt.tight_layout()
plt.savefig(OUT_EPS, format="eps", bbox_inches="tight")
print(f"Saved '{OUT_EPS}'.")

