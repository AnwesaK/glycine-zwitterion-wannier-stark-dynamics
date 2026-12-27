import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def biexp_norm(t, a1, tau1, tau2):
    return a1 * np.exp(-t / tau1) + (1.0 - a1) * np.exp(-t / tau2)

def fit_panel(ax, file_dict, panel_name, panel_letter, func_label, x_max_plot, show_legend=False):
    colors = {
        "COO-": "#E6B800",  # Gold/Yellow
        "NH3+": "#6A287E",  # Purple
        "CH2":  "#0000CC",  # Blue
        "H2O":  "#660000"   # Dark Maroon
    }

    results = []

    for label, (file_path, max_time) in file_dict.items():
        if not os.path.exists(file_path):
            print(f"Warning: File '{file_path}' not found. Skipping.")
            continue

        df = pd.read_csv(
            file_path,
            sep=r'[\s,]+',
            engine='python',
            comment='#',
            header=None
        )
        df = df[~df.iloc[:, 0].astype(str).str.startswith('@')].astype(float)

        is_ori_h2o = ("C_l^2" in panel_name) and (label == "H2O") and (df.shape[1] >= 3)
        col_idx = 2 if is_ori_h2o else 1
        t = df.iloc[:, 0].values
        y = df.iloc[:, col_idx].values

        if max_time is not None:
            mask = t <= max_time
            t_fit, y_fit = t[mask], y[mask]
        else:
            t_fit, y_fit = t, y

        p0 = [0.5, 0.2, 3.0]
        bounds = ([0.0, 1e-4, 1e-4], [1.0, np.inf, np.inf])

        popt, pcov = curve_fit(biexp_norm, t_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
        perr = np.sqrt(np.diag(pcov))

        a1, tau1, tau2 = popt
        err_a1, err_tau1, err_tau2 = perr
        a2 = 1.0 - a1
        err_a2 = err_a1

        # Swap parameters and covariance rows/columns if tau1 > tau2
        if tau1 > tau2:
            tau1, tau2 = tau2, tau1
            err_tau1, err_tau2 = err_tau2, err_tau1
            a1, a2 = a2, a1
            # Reorder pcov for [a2, tau2, tau1] -> note d(a2)/d(a1) = -1
            J_swap = np.array([
                [-1.0, 0.0, 0.0],
                [ 0.0, 0.0, 1.0],
                [ 0.0, 1.0, 0.0]
            ])
            pcov = J_swap @ pcov @ J_swap.T

        # Integrated average relaxation time <tau> and full covariance error propagation
        tau_avg = a1 * tau1 + a2 * tau2
        grad = np.array([tau1 - tau2, a1, 1.0 - a1])
        var_tau_avg = grad @ pcov @ grad
        err_tau_avg = np.sqrt(max(0.0, var_tau_avg))

        # R-squared goodness of fit
        residuals = y_fit - biexp_norm(t_fit, a1, tau1, tau2)
        r_squared = 1 - (np.sum(residuals**2) / np.sum((y_fit - np.mean(y_fit))**2))

        results.append({
            "Panel": panel_name,
            "Group": label,
            "Range (ps)": f"0-{max_time}" if max_time else f"0-{t[-1]:.1f}",
            "a1": f"{a1:.4f} ± {err_a1:.4f}",
            "tau1 (ps)": f"{tau1:.4f} ± {err_tau1:.4f}",
            "a2": f"{a2:.4f} ± {err_a2:.4f}",
            "tau2 (ps)": f"{tau2:.4f} ± {err_tau2:.4f}",
            "<tau> (ps)": f"{tau_avg:.4f} ± {err_tau_avg:.4f}",
            "R2": round(r_squared, 4)
        })

        c = colors.get(label, None)
        ax.plot(t, y, '-', color=c, alpha=0.45, linewidth=1.2)
        ax.plot(t_fit, biexp_norm(t_fit, a1, tau1, tau2), '--', color=c, linewidth=2.0, label=label)

    ax.set_xlim(0, x_max_plot)
    ax.set_ylim(0, 1.0)
    ax.set_xlabel("Time (ps)", fontsize=11)
    ax.tick_params(direction='in', top=True, right=True, length=5)

    ax.text(0.45, 0.80, panel_letter, transform=ax.transAxes, fontsize=11)
    ax.text(0.08, 0.12, func_label, transform=ax.transAxes, fontsize=11)

    if show_legend:
        ax.legend(frameon=False, loc="upper right", fontsize=9.5, handlelength=1.2)

    results_df = pd.DataFrame(results)
    print(f"\n=== {panel_letter} {panel_name} ===")
    print(results_df.drop(columns=["Panel"]).to_string(index=False))
    return results_df

if __name__ == "__main__":
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    plt.subplots_adjust(wspace=0.06)

    # Panel (a): S_HB(t)
    panel_a_files = {
        "COO-": ("shb_coo.dat", None),
        "NH3+": ("shb_nh3.dat", 1.8),
        "CH2":  ("shb_ch2.dat", None),
        "H2O":  ("shb_h2o.dat", None)
    }
    df_a = fit_panel(axes[0], panel_a_files, "S_HB(t)", "(a)", r"$S_{\mathrm{HB}}(t)$", x_max_plot=4, show_legend=True)

    # Panel (b): C_l^2(t)
    panel_b_files = {
        "COO-": ("ori_coo_6ps.dat", None),
        "NH3+": ("ori_nh3_6ps.dat", 1.5),
        "CH2":  ("ori_ch2_6ps.dat", None),
        "H2O":  ("ori_coo_6ps.dat", None)
    }
    df_b = fit_panel(axes[1], panel_b_files, "C_l^2(t)", "(b)", r"$C_l^2(t)$", x_max_plot=6, show_legend=False)

    # Panel (c): S_R(t)
    panel_c_files = {
        "COO-": ("res_co2_6ps.dat", 6.0),
        "NH3+": ("res_nh3_6ps.dat", 6.0),
        "CH2":  ("res_ch2_6ps.dat", 6.0),
        "H2O":  ("res_h2o_6ps.dat", 6.0)
    }
    df_c = fit_panel(axes[2], panel_c_files, "S_R(t)", "(c)", r"$S_{\mathrm{R}}(t)$", x_max_plot=6, show_legend=False)

    # Export combined table with uncertainties and save figure
    all_results = pd.concat([df_a, df_b, df_c], ignore_index=True)
    all_results.to_csv("all_biexponential_fits_with_errors.csv", index=False)
    plt.savefig("biexponential_fits_3panels.png", dpi=300, bbox_inches="tight")
    plt.savefig("biexponential_fits_3panels.eps", format="eps", bbox_inches="tight")
    plt.savefig("biexponential_fits_3panels.pdf", format="pdf", bbox_inches="tight")
    plt.show()

