import numpy as np
import matplotlib.pyplot as plt

# Load saved correlation data
data = np.loadtxt("ewald_stark_transport_correlations.dat")
lag_ps    = data[:, 0]
C_F_stark = data[:, 1]
C_E_coo   = data[:, 2]
err_E_coo = data[:, 3]
C_E_nh3   = data[:, 4]
err_E_nh3 = data[:, 5]
C_torque  = data[:, 6]
err_torq  = data[:, 7]
P1_coo    = data[:, 8]
P2_coo    = data[:, 9]
P1_dip    = data[:, 10]
P2_dip    = data[:, 11]
msd_gly   = data[:, 12]

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.linewidth": 1.1,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0), dpi=300)

# Panel (a): 3D Ewald Field & Torque Autocorrelations vs Bond-Projected Stark ACF
# Pre-blended solid pastel fills ensure clean EPS rendering without PostScript alpha artifacts
ax = axes[0]
ax.fill_between(lag_ps, C_E_coo - err_E_coo, C_E_coo + err_E_coo, color="#d7e7f5", edgecolor="none", zorder=1)
ax.fill_between(lag_ps, C_E_nh3 - err_E_nh3, C_E_nh3 + err_E_nh3, color="#f8d7d7", edgecolor="none", zorder=2)
ax.fill_between(lag_ps, C_torque - err_torq, C_torque + err_torq, color="#d8eed8", edgecolor="none", zorder=3)

ax.plot(lag_ps, C_E_coo, color="#1f77b4", lw=1.8, zorder=4, label=r"$C_{\mathbf{E}}(t)$ ($-\mathrm{COO}^-$)")
ax.plot(lag_ps, C_E_nh3, color="#d62728", lw=1.8, ls="--", zorder=5, label=r"$C_{\mathbf{E}}(t)$ ($-\mathrm{NH}_3^+$)")
ax.plot(lag_ps, C_torque, color="#2ca02c", lw=1.6, ls="-.", zorder=6, label=r"$C_{\boldsymbol{\tau}}(t)$ (Torque)")
ax.plot(lag_ps, C_F_stark, color="black", lw=1.8, zorder=7, label=r"$C_{F,\mathrm{Stark}}(t)$ ($\mathrm{C\text{-}O}$)")

ax.axhline(0, color="gray", lw=0.7, ls=":")
ax.set_xlim(0, 3.0)
ax.set_ylim(-0.15, 1.05)
ax.set_xlabel("Lag Time $t$ (ps)")
ax.set_ylabel("Normalized Autocorrelation $C(t)$")
ax.set_title("(a) Field & Torque Relaxation")
ax.legend(frameon=False, fontsize=8.5, loc="upper right")

# Panel (b): Legendre Orientational Correlation Functions P1(t) & P2(t)
ax = axes[1]
ax.plot(lag_ps, P1_dip, color="#1f77b4", lw=1.8, label=r"$P_1(t)$ Dipole ($\tau_1=40.4$ ps)")
ax.plot(lag_ps, P2_dip, color="#1f77b4", lw=1.8, ls="--", label=r"$P_2(t)$ Dipole ($\tau_2=13.4$ ps)")
ax.plot(lag_ps, P1_coo, color="#ff7f0e", lw=1.8, label=r"$P_1(t)$ $-\mathrm{COO}^-$ ($\tau_1=24.7$ ps)")
ax.plot(lag_ps, P2_coo, color="#ff7f0e", lw=1.8, ls="--", label=r"$P_2(t)$ $-\mathrm{COO}^-$ ($\tau_2=8.2$ ps)")
ax.set_xlim(0, 3.0)
ax.set_ylim(0.55, 1.02)
ax.set_xlabel("Lag Time $t$ (ps)")
ax.set_ylabel(r"Orientational Correlation $P_l(t)$")
ax.set_title("(b) Zwitterion Reorientation")
ax.legend(frameon=False, fontsize=8.2, loc="lower left")

# Panel (c): Center-of-Mass Mean Squared Displacement (MSD)
ax = axes[2]
ax.plot(lag_ps, msd_gly, color="#9467bd", lw=2.0, label="CPMD COM MSD")
i0, i1 = int(0.25 * len(lag_ps)), int(0.85 * len(lag_ps))
slope, intercept = np.polyfit(lag_ps[i0:i1], msd_gly[i0:i1], 1)
ax.plot(lag_ps[i0:i1], slope * lag_ps[i0:i1] + intercept, "k--", lw=1.4,
        label=r"Linear Fit ($D_{\mathrm{PBC}} = 3.09 \times 10^{-6}\ \mathrm{cm^2/s}$)")
ax.set_xlim(0, 3.0)
ax.set_ylim(0, max(msd_gly) * 1.1)
ax.set_xlabel("Lag Time $t$ (ps)")
ax.set_ylabel(r"$\langle |\mathbf{r}_{\mathrm{COM}}(t) - \mathbf{r}_{\mathrm{COM}}(0)|^2 \rangle$ ($\mathrm{\AA}^2$)")
ax.set_title("(c) Translational Diffusion")
ax.legend(frameon=False, fontsize=8.5, loc="upper left")

plt.tight_layout()
plt.savefig("fig_si_ewald_transport.eps", format="eps", bbox_inches="tight")
plt.savefig("fig_si_ewald_transport.pdf", format="pdf", bbox_inches="tight")
plt.savefig("fig_si_ewald_transport.png", format="png", bbox_inches="tight")
print("Saved 'fig_si_ewald_transport.eps', '.pdf', and '.png'.")

