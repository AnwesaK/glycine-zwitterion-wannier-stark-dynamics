# Electrostatic Locking versus Hydrophobic Pauli Decoupling: *Ab Initio* Wannier Stark Fields and Vibrational Spectral Diffusion in Aqueous Zwitterionic Glycine

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Software DOI](https://img.shields.io/badge/Software%20DOI-<10.5281%2Fzenodo.25687611>-blue.svg)](https://doi.org/<10.5281/zenodo.25687611>)
[![Dataset DOI](https://img.shields.io/badge/Dataset%20DOI-<10.5281%2Fzenodo.25681373>-teal.svg)](https://doi.org/<10.5281/zenodo.25681373>)

Fortran and Python analysis codes, quantum-chemical inputs/outputs, processed time-correlation datasets, and figure-generation scripts accompanying the manuscript:

> **Electrostatic Locking versus Hydrophobic Pauli Decoupling: *Ab Initio* Wannier Stark Fields and Vibrational Spectral Diffusion in Aqueous Zwitterionic Glycine**  
> Anwesa Karmakar  
> *Department of Chemistry, Indian Institute of Technology Kanpur, Kanpur 208016, Uttar Pradesh, India*  
> *Physics and Chemistry of Materials (T-1) Division, Los Alamos National Laboratory, Los Alamos, NM 87545, United States*  

---

## Overview

This repository provides a reproducible first-principles workflow connecting static continuum electrostatics, sub-picosecond hydration-shell kinetics, nonlinear vibrational spectral diffusion, and macroscopic solute transport in aqueous zwitterionic glycine-d₅ (\(^+\mathrm{D}_3\mathrm{N\text{--}CD}_2\mathrm{\text{--}COO}^-\)) solvated by \(63\,\mathrm{D}_2\mathrm{O}\) molecules (\(L = 12.418\text{ \AA}\), ρ = 1.16 g cm⁻³):

- **Static Quantum Electrostatics (`adf_cosmors/` & `orca_cosmors/`):** Scalar-relativistic ZORA-BP86/TZP COSMO-RS calculations (ADF 2017) and openCOSMO-RS / ORCA surface screening charge density (σ-profile) and solvation free-energy workflows (μ = 14.55 D, \(\Delta G_{\mathrm{solv}} \approx -65\text{ kcal/mol}\)).
- **Equilibrium Solvation Dynamics (`74 ps` BLYP-D2 CPMD Trajectory):** Site-specific continuous hydrogen-bond survival \(S_{\mathrm{HB}}(t)\), second-order dipole orientational relaxation \(C_l^2(t)\), and continuous hydration-shell residence \(S_{\mathrm{R}}(t)\) (\(t^* = 2.0\text{ ps}\) recrossing allowance) across \(-\mathrm{COO}^-\), \(-\mathrm{ND}_3^+\), \(-\mathrm{CD}_2-\), and bulk \(\mathrm{D}_2\mathrm{O}\).
- **Wavelet Spectral Diffusion & 3D Ewald Wannier Stark Fields (`58.99 ps`, `4,879` frames):** Continuous Morlet wavelet transform (CWT) instantaneous frequencies synchronized with 3D Ewald-summed Maximally Localized Wannier Function (MLWF) electric fields (267 doubly occupied Wannier centers, \(q_W = -2.0\,e\)) across all four vibrational probes.
- **Green--Kubo Dielectric Friction & Zwitterionic Transport:** Fluctuating electrostatic force and torque time-correlation functions linking sub-picosecond solvent field decay to translational (\(D_{\mathrm{PBC}}\)) and rotational (\(D_{\mathrm{rot}}\)) diffusion.

---

## Repository Structure

```text
glycine-zwitterion-wannier-stark-dynamics/
├── README.md
├── LICENSE
├── adf_cosmors/                     # ADF 2017 scalar-relativistic ZORA-BP86/TZP COSMO calculations
│   ├── h2o                          # Run script for H2O (gas-phase + COSMO-RS)
│   ├── h2o.out.14386                # Complete ADF output for H2O
│   ├── h2o.t21                      # Binary TAPE21 checkpoint for H2O
│   ├── zgly                         # Run script for zwitterionic glycine (gas-phase + COSMO-RS)
│   ├── zgly.out.14382               # Complete ADF output for zwitterionic glycine
│   └── zgly.t21                     # Binary TAPE21 checkpoint for zwitterionic glycine
├── orca_cosmors/                    # ORCA / openCOSMO-RS solvation input & output
│   ├── cosmors_zgly.inp
│   └── cosmors_zgly.out
├── fortran_dynamics/                # Fortran 77/90 trajectory correlation & CWT frequency codes
│   ├── cwt_frequency_extraction.f   # Morlet CWT instantaneous vibrational frequency tracker
│   ├── hydrogenbond_dynamics.f      # Continuous H-bond survival probability S_HB(t)
│   ├── orientational_relaxation.f   # Dipole-axis Legendre orientational TCFs C_l^1(t), C_l^2(t)
│   ├── residence_dynamics_co2.f     # Hydration-shell residence S_R(t) for -COO- & bulk D2O
│   ├── residence_dynamics_nh3.f     # Fast pre-indexed residence S_R(t) for -ND3+
│   ├── residence_dynamics_ch2.f     # Fast pre-indexed residence S_R(t) for -CD2-
│   ├── sort_od_modes_contour.f      # Interfacial vs. bulk O-D frequency/distance sorting
│   └── dos_histogram_contour.f      # 2D joint probability contour & conditional <omega>(R)
├── python_stark_transport/          # Python 3 Ewald MLWF Stark, Green-Kubo & figure scripts
│   ├── od_ewald_stark_analysis.py   # 3D Ewald Wannier Stark fields & bootstrap FFCF (126 O-D modes)
│   ├── wannier_stark_co2.py         # 3D Ewald Wannier Stark field & FFCF for -COO-
│   ├── wannier_stark_nd3.py         # 3D Ewald Wannier Stark field & FFCF for -ND3+
│   ├── wannier_stark_cd2.py         # 3D Ewald Wannier Stark field, FFCF & Pauli compression for -CD2-
│   ├── ewald_stark_to_transport.py  # Quantum dipole, Ewald fields, Green-Kubo friction & MSD/P_l(t)
│   ├── bi_exponentialfits_3panels.py# 3-panel biexponential fits with uncertainties (S_HB, C_l^2, S_R)
│   ├── plot_stark_ffcf-all.py       # 2-panel linear/log FFCF vs. Wannier field ACF plots
│   ├── plot_ewald_stark_transport.py# 3-panel Ewald field/torque, P1/P2 reorientation & MSD plot
│   ├── plot_si_gk_convergence.py    # Running Green-Kubo dielectric friction plateau diagnostic
│   └── updated_summary_three_panels_with_errors.py  # 3-panel summary figure (4-tier dynamics, H-bond lock, COSMO-RS charges)
├── data_74ps_summary/               # Equilibrium correlation decays (0–6 ps) from 74 ps CPMD trajectory
│   ├── shb_coo.dat, shb_nh3.dat, shb_ch2.dat, shb_h2o.dat
│   ├── ori_coo_6ps.dat, ori_nh3_6ps.dat, ori_ch2_6ps.dat, ori_h2o_6ps.dat
│   └── res_co2_6ps.dat, res_nh3_6ps.dat, res_ch2_6ps.dat, res_h2o_6ps.dat
└── data_59ps_summary/               # CWT frequency series, Wannier Stark ACFs & transport data (58.99 ps)
    ├── d2o_frequencies.dat, co_frequencies.dat, nd3_frequencies.dat, cd2_frequencies.dat
    ├── od_stark_ffcf_comparison.dat, coo_stark_ffcf_comparison.dat
    ├── nd3_stark_ffcf_comparison.dat, cd2_stark_ffcf_comparison.dat
    └── ewald_stark_transport_correlations.dat
```

---

## Key Quantitative Benchmarks

| Hydration Domain / Probe | $\tau_{\mathrm{HB}}$ (ps) | $\tau_{\mathrm{or}}$ (ps) | $\tau_{\mathrm{res}}$ (ps) | $\tau_{2,\mathrm{FFCF}}$ (ps) | $\tau_{2,F}$ (ps) | Coupling Ratio $\tau_{2,\mathrm{FFCF}}/\tau_{2,F}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Carboxylate ($-\mathrm{COO}^-$)** | $2.622 \pm 0.005$ | $4.035 \pm 0.020$ | $10.939 \pm 0.006$ | $2.74$ | $1.45$ | $1.89$ (H-Bond Pinning) |
| **Ammonium ($-\mathrm{ND}_3^+$)** | $0.715 \pm 0.003$ | $2.127 \pm 0.025$ | $9.258 \pm 0.010$ | $1.11$ | $1.62$ | $0.69$ ($C_3$ Rotor Switching) |
| **Methylene ($-\mathrm{CD}_2-$)** | $2.306 \pm 0.003$ | $3.505 \pm 0.011$ | $19.977 \pm 0.008$ | $0.77$ | $2.03$ | $0.38$ (Pauli Decoupling) |
| **Bulk Solvent ($\mathrm{D}_2\mathrm{O}$)** | $1.954 \pm 0.001$ | $3.319 \pm 0.007$ | $11.157 \pm 0.002$ | $1.24$ | $1.31$ | $0.95$ (1:1 Stark Voltmeter) |

---

## Raw Trajectory Archive (Zenodo)

The full-length BLYP-D2 CPMD trajectories (`74 ps` and `58.99 ps` production windows), Maximally Localized Wannier Function center trajectories (`ion_cen.xyz`), and `10 ps` GFN2-xTB nanodroplet trajectory (`xtb.trj`) are archived on Zenodo:

- **Zenodo Dataset DOI:** [https://doi.org/10.5281/zenodo.25681374](https://doi.org/10.5281/zenodo.25681374)

---

## Usage & Requirements

- **Fortran Codes:** Standard Fortran 77/90 compatible with `gfortran -O3` (no external libraries required).
- **Python Scripts:** Python $\ge 3.10$ with `numpy`, `scipy`, and `matplotlib`:
  ```bash
  pip install numpy scipy matplotlib
  cd python_stark_transport
  python3 bi_exponentialfits_3panels.py
  python3 plot_stark_ffcf-all.py
  python3 plot_ewald_stark_transport.py
  python3 plot_si_gk_convergence.py
  python3 updated_summary_three_panels_with_errors.py
  ```

---

## Acknowledgments

This work was supported in part by the Department of Science and Technology (DST), Government of India, and the Laboratory Directed Research and Development (LDRD) program (Grant No. `20170046DR`) at Los Alamos National Laboratory.

---

## Citation

If you use the codes, processed correlation datasets, or raw trajectories from this repository in your research, please cite both the accompanying manuscript and the archived Zenodo dataset:

```bibtex
@article{Karmakar2026_GlycineWannierStark,
  author  = {Karmakar, Anwesa},
  title   = {Electrostatic Locking versus Hydrophobic Pauli Decoupling: Ab Initio Wannier Stark Fields and Vibrational Spectral Diffusion in Aqueous Zwitterionic Glycine},
  journal = {The Journal of Physical Chemistry B},
  year    = {2026},
  note    = {Submitted}
}

@dataset{Karmakar2026_GlycineZenodo,
  author    = {Karmakar, Anwesa},
  title     = {Ab Initio CPMD Trajectories, Maximally Localized Wannier Function Centers, and GFN2-xTB Droplet Trajectories for Aqueous Zwitterionic Glycine},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25681374},
  url       = {https://doi.org/10.5281/zenodo.25681374}
}
```
