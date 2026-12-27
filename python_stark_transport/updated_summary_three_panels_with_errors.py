import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.default": "regular",
    "axes.linewidth": 1.0,
})

fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.7))
plt.subplots_adjust(wspace=0.28)

err_kw = dict(ecolor="black", elinewidth=1.0, capsize=2.8, capthick=1.0)

# ==============================================================================
# PANEL (a): Four-Tier Solvation & FFCF Timescales (74 ps Trajectory)
# ==============================================================================
ax = axes[0]
groups = [
    r"$-\mathrm{ND}_3^+$" + "\n(Donor)",
    r"$-\mathrm{CD}_2-$" + "\n(Hydrophobic)",
    r"$-\mathrm{COO}^-$" + "\n(Acceptor)",
    r"Bulk $\mathrm{D}_2\mathrm{O}$" + "\n(Ref.)",
]
x = np.arange(len(groups))
width = 0.20

tau_ffcf = np.array([1.11,   0.77,   2.74,   1.24])
err_ffcf = np.array([0.08,   0.06,   0.15,   0.08])

tau_hb   = np.array([0.715,  2.306,  2.622,  1.954])
err_hb   = np.array([0.003,  0.003,  0.005,  0.001])

tau_or   = np.array([2.127,  3.505,  4.035,  3.319])
err_or   = np.array([0.025,  0.011,  0.020,  0.007])

tau_res  = np.array([9.258, 19.977, 10.939, 11.157])
err_res  = np.array([0.010,  0.008,  0.006,  0.002])

b1 = ax.bar(x - 1.5 * width, tau_ffcf, width, yerr=err_ffcf, error_kw=err_kw,
            color="#e66101", edgecolor="black", linewidth=0.7, label=r"$\tau_{\mathrm{FFCF,slow}}$", zorder=3)
b2 = ax.bar(x - 0.5 * width, tau_hb,   width, yerr=err_hb,   error_kw=err_kw,
            color="#2b8cbe", edgecolor="black", linewidth=0.7, label=r"$\tau_{\mathrm{HB}}$", zorder=3)
b3 = ax.bar(x + 0.5 * width, tau_or,   width, yerr=err_or,   error_kw=err_kw,
            color="#31a354", edgecolor="black", linewidth=0.7, label=r"$\tau_{\mathrm{or}}$", zorder=3)
b4 = ax.bar(x + 1.5 * width, tau_res,  width, yerr=err_res,  error_kw=err_kw,
            color="#6a51a3", edgecolor="black", linewidth=0.7, label=r"$\tau_{\mathrm{res}}$", zorder=3)

for bars, errs, col in [
    (b1, err_ffcf, "#b34700"),
    (b2, err_hb,   "#1c6387"),
    (b3, err_or,   "#1f6e37"),
    (b4, err_res,  "#4a3578"),
]:
    for bar, err in zip(bars, errs):
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2.0, h + err + 0.30, f"{h:.2f}",
                ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=col)

ax.grid(axis="y", ls=":", color="#d9d9d9", zorder=0)
ax.set_xticks(x)
ax.set_xticklabels(groups, fontsize=9.2)
ax.set_ylabel("Relaxation Timescale (ps)", fontsize=10.5)
ax.set_ylim(0, 24.5)
ax.set_title("(a) Four-Tier Solvation & FFCF Timescales", fontsize=11.0, fontweight="bold", pad=8)
ax.tick_params(direction="in", top=True, right=True, length=4)
ax.legend(frameon=True, facecolor="white", framealpha=1.0, edgecolor="#cccccc",
          loc="upper left", fontsize=8.4, ncol=2)

# ==============================================================================
# PANEL (b): H-Bond Pinning vs. Hydrophobic Decoupling
# ==============================================================================
ax = axes[1]
diag = np.linspace(0.2, 3.2, 200)
ax.fill_between(diag, 0.75 * diag, 1.25 * diag, color="#ebebeb", lw=0,
                label=r"$\pm 25\%$ Coupling Band", zorder=1)
ax.plot(diag, diag, ls="--", color="black", lw=1.3,
        label=r"1:1 H-Bond Lock ($\tau_{\mathrm{FFCF}} = \tau_{\mathrm{HB}}$)", zorder=2)

pts = [
    (0.715, 1.11, 0.003, 0.08, "#e66101", "o", r"$-\mathrm{ND}_3^+$ Donor",          (10,   4)),
    (1.954, 1.76, 0.001, 0.08, "#dd1c77", "D", r"Bulk $\mathrm{D}_2\mathrm{O}$ ($\tau_3 = 1.76\ \mathrm{ps}$)", (-62, 14)),
    (2.622, 2.74, 0.005, 0.15, "#756bb1", "^", r"$-\mathrm{COO}^-$ Acceptor (Locked)", (-122, -18)),
    (2.306, 0.77, 0.003, 0.06, "#1b9e77", "s", r"$-\mathrm{CD}_2-$ Core (Decoupled)",  (-64, -17)),
]

for xval, yval, xerr, yerr, col, marker, lbl, offset in pts:
    ax.errorbar(xval, yval, xerr=xerr, yerr=yerr, fmt=marker, markersize=8.5,
                color=col, markeredgecolor="black", markeredgewidth=0.9,
                ecolor="black", elinewidth=1.0, capsize=3.0, zorder=4)
    ax.annotate(lbl, (xval, yval), xytext=offset, textcoords="offset points",
                fontsize=8.5, fontweight="bold", color=col, zorder=5)

ax.grid(True, ls=":", color="#d9d9d9", zorder=0)
ax.set_xlim(0.25, 3.15)
ax.set_ylim(0.25, 3.15)
ax.set_xlabel(r"H-Bond Lifetime $\tau_{\mathrm{HB}}$ (ps)", fontsize=10.5)
ax.set_ylabel(r"Slow Spectral Diffusion $\tau_{\mathrm{FFCF,slow}}$ (ps)", fontsize=10.5)
ax.set_title("(b) H-Bond Pinning vs. Hydrophobic Decoupling", fontsize=11.0, fontweight="bold", pad=8)
ax.tick_params(direction="in", top=True, right=True, length=4)
ax.legend(frameon=True, facecolor="white", framealpha=1.0, edgecolor="#cccccc",
          loc="upper left", fontsize=8.2)

# ==============================================================================
# PANEL (c): Electronic Charge vs. Stark Sensitivity (Aligned & Collision-Free)
# ==============================================================================
ax1 = axes[2]
domains = [r"$-\mathrm{ND}_3^+$", r"$-\mathrm{CD}_2-$", r"$-\mathrm{COO}^-$"]
x_c = np.arange(len(domains))

vdd_charges       = np.array([+0.70, +0.14, -0.84])
hirshfeld_charges = np.array([+0.65, +0.14, -0.79])

stark_rates = np.array([0.358, 0.050, 0.047])
stark_errs  = np.array([0.023, 0.030, 0.015])

w_c = 0.28
ax1.axhline(0.0, color="black", ls="-", lw=1.0, zorder=2)
ax1.grid(axis="y", ls=":", color="#d9d9d9", zorder=0)

ax1.bar(x_c - w_c / 2, vdd_charges, w_c, color="#4c8cb5", edgecolor="black",
        linewidth=0.7, label="COSMO-RS VDD Charge ($e$)", zorder=3)
ax1.bar(x_c + w_c / 2, hirshfeld_charges, w_c, color="#76c7b7", edgecolor="black",
        linewidth=0.7, label="COSMO-RS Hirshfeld Charge ($e$)", zorder=3)

ax1.set_ylabel("Group Charge ($e$)", fontsize=10.5, color="#2b5c8f")
ax1.tick_params(axis="y", labelcolor="#2b5c8f", direction="in", length=4)
ax1.set_ylim(-1.05, 1.05)
ax1.set_xticks(x_c)
ax1.set_xticklabels(domains, fontsize=10.0)
ax1.tick_params(axis="x", direction="in", top=True, length=4)

ax2 = ax1.twinx()
ax2.errorbar(x_c, stark_rates, yerr=stark_errs, fmt="o-", color="#e66101",
             lw=2.2, markersize=7.0, markeredgecolor="black", markeredgewidth=0.8,
             ecolor="#e66101", elinewidth=1.3, capsize=3.5,
             label=r"$|\Delta\mu_{\mathrm{sym/diff}}|$ ($\mathrm{cm}^{-1}/(\mathrm{MV/cm})$)", zorder=5)
ax2.set_ylabel(r"Stark Tuning Rate ($\mathrm{cm}^{-1}/(\mathrm{MV/cm})$)", fontsize=10.0, color="#c85a00")
ax2.tick_params(axis="y", labelcolor="#c85a00", direction="in", length=4)
ax2.set_ylim(0.0, 0.45)

ax1.set_title("(c) Electronic Charge vs. Stark Sensitivity", fontsize=11.0, fontweight="bold", pad=8)

lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax2.legend(lines1 + lines2, labels1 + labels2, frameon=True, facecolor="white",
           framealpha=1.0, edgecolor="#cccccc", loc="upper right", fontsize=7.6)

plt.savefig("updated_summary_three_panels_with_errors.eps", format="eps", bbox_inches="tight")
plt.savefig("updated_summary_three_panels_with_errors.pdf", format="pdf", bbox_inches="tight")
plt.savefig("updated_summary_three_panels_with_errors.png", dpi=300, bbox_inches="tight")
print("Saved updated_summary_three_panels_with_errors.eps / .pdf / .png cleanly!")

