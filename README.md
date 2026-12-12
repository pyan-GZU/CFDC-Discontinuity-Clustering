# CFDC: Stepwise Decoupled Correction–Fusion–Denoising Clustering for Underground Photogrammetric Discontinuities

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2020a%2B%20(Zero%20Toolboxes)-orange.svg)](https://www.mathworks.com/)

Official zero-toolbox MATLAB implementation accompanying the manuscript submitted to ***Earth Science Informatics***:

> **A Stepwise Decoupled Correction–Fusion–Denoising Clustering Model for Underground Photogrammetric Discontinuities: Methodological Validation and Geological–Metallogenic–Engineering Implications**
>
> **Peng Yan**$^{1,2}$ (ORCID: [0009-0004-3356-0626](https://orcid.org/0009-0004-3356-0626), `gs.pyan24@gzu.edu.cn`), **Chen Wang**$^{3,*}$ (ORCID: [0000-0001-9847-851X](https://orcid.org/0000-0001-9847-851X), `cwang@gzu.edu.cn`)
>
> $^1$ College of Resources and Environmental Engineering, Guizhou University, Guiyang 550025, China  
> $^2$ Beijing Hualong Holding Group Co., Ltd., Beijing, China  
> $^3$ Mining College, Guizhou University, Guiyang 550025, China ($^*$Corresponding author)

---

## Overview

The **Correction–Fusion–Denoising Clustering (CFDC)** framework extracts unbiased, spatially coherent, and noise-free dominant discontinuity sets from underground 3D close-range photogrammetric datasets through four strictly sequential, non-coupled steps:

1. **Step 1 (Correction — `step1_terzaghi_weights.m`)**: Inverts each drift-window plane normal via SVD of 3D fracture centroids and computes 15°-cutoff Terzaghi orientation-bias weights along with window planarity metrics ($\mathrm{RMS}_w$, $\sigma_3/\sigma_2$).
2. **Step 2 (Fusion — `step2_spatial_fusion.m`)**: Applies single-pass local 3D spatial–orientation bilateral fusion using an angular Gaussian affinity kernel $a_{ij} = \exp(-\theta_{ij}^2 / (2\sigma_\theta^2))$ and local orientation tensor eigendecomposition.
3. **Step 3 (Clustering & $K^*$ Selection — `step3_select_k_and_cluster.m`)**: Performs Terzaghi-weighted axial K-means (with optional 35° truncated spherical loss, density-guarded seeding, and semi-supervised clamping) paired with a distribution-free two-tier geodesic elbow (WWCSS) and weighted spherical silhouette selection rule ($\Delta_r \ge 25\%$, $\bar{S}_w \ge 0.50$, $\Delta\Omega_{\min} \ge 20^\circ$).
4. **Step 4 (Denoising — `step4_denoise_uniform_bg.m`)**: Returns to raw unit normals to isolate uniform spherical background noise (**Set 0**) via a bipolar Watson + uniform Bayesian mixture, then refits unbiased principal axes and concentrations.

---

## Repository Structure

```text
CFDC-Discontinuity-Clustering/
├── README.md                                           # Documentation & quick-start guide
├── LICENSE                                             # MIT License
├── CITATION.cff                                        # Machine-readable citation metadata (GitHub/Zenodo)
├── demo_synthetic_CFDC.m                               # One-click reproducible benchmark & figure generator
├── src/                                                # Core zero-toolbox CFDC library
│   ├── clustering_CFDC.m                               # Canonical entry point
│   ├── clustering_TW_SL_WMM.m                          # Core 4-step pipeline implementation
│   ├── step1_terzaghi_weights.m                        # Step 1: SVD wall inversion & Terzaghi weighting
│   ├── step2_spatial_fusion.m                          # Step 2: Angular Gaussian bilateral spatial fusion
│   ├── step3_select_k_and_cluster.m                    # Step 3: Weighted axial K-means & two-tier K* selection
│   ├── step4_denoise_uniform_bg.m                      # Step 4: Raw-normal uniform-background denoising
│   └── watson_math_kit.m                               # Overflow-free bipolar Watson numerical toolkit
├── benchmark/                                          # Synthetic benchmark & evaluation utilities
│   ├── generate_synthetic_drift.m                      # 3D multi-lithology crosscut drift generator (Sect. 4.1)
│   └── evaluate_clustering_metrics.m                   # Zero-toolbox Axis Error, ARI, NMI, and Set 0 F1
└── plotting/                                           # Self-contained 600 DPI publication figure scripts
    ├── Fig3_Synthetic_Ablation_Stereonets.m            # Fig. 3: 1x4 ablation stereonet comparison
    ├── Fig4_Synthetic_ModelSelection_MC20_NoiseSweep.m # Fig. 4: Two-tier K* selection & 20-seed MC sweep
    ├── Fig5_Supplemental_Validation_6Panel.m           # Fig. 5: 6-panel methodological audit (sigma_theta, k_nn, gamma_min, semi-sup, convergence, SVD)
    ├── plot_schmidt_base.m                             # Lower-hemisphere equal-area Schmidt stereonet helper
    └── save_sci_figure.m                               # 600 DPI PNG/TIF + vector PDF/SVG exporter
```

---

## Requirements

* **MATLAB R2020a or newer** (pure base MATLAB — **no additional toolboxes required**).
* Tested on Windows, macOS, and Linux.

---

## Quick Start

### 1. Reproduce the Synthetic Benchmark and Publication Figures (One Click)

Open MATLAB, navigate to the repository root folder, and run:

```matlab
demo_synthetic_CFDC
```

This script automatically:
* Generates the 20%-noise 3D multi-lithology synthetic drift benchmark ($N = 1,500$);
* Runs the ablation study (Table 3) and two-tier $K \in [2, 7]$ set-number selection;
* Executes the 20-seed Monte Carlo sweep across 0%–40% uniform blasting noise;
* Runs the 6-panel methodological audit ($\sigma_\theta$, $k_{\mathrm{nn}}$, $\gamma_{\min}$, $\eta_{\mathrm{cross}}$, semi-supervised clamping, monotone convergence, and SVD wall planarity);
* Exports Excel tables to `results/` and 600 DPI publication figures (**Fig. 3**, **Fig. 4**, and **Fig. 5**) to `outputs/figures/`.

*(Tip: set `fast_mode = true;` in `demo_synthetic_CFDC.m` for a quick ~20-second verification run.)*

### 2. Apply CFDC to Your Own Photogrammetric Dataset

```matlab
addpath('src');

% Poles: N x 3 upper-hemisphere unit normals in ENU coordinates
% XYZ:   N x 3 fracture centroids (m)
% WinID: N x 1 window identifiers (string, cellstr, or numeric)

cfg = struct( ...
    'use_terz',        true,  ...
    'gamma_min_deg',   15.0,  ...
    'use_spatial',     true,  ...
    'neighbor_mode',   'knn_same_window', ... % restricts 3D k-NN to each window
    'k_nn',            25,    ...
    'sigma_theta_deg', 15.0,  ...
    'k_select_mode',   'two_tier', ...        % Section 3.3 3-condition guardrail
    'use_noise',       true,  ...
    'cap_deg',         90.0,  ...             % 90 deg for broad field rock; 35 deg for severe-noise concentrated rock
    'noise_thresh',    0.50,  ...
    'seed',            42);

res = clustering_CFDC(Poles, XYZ, WinID, 2:5, cfg);

fprintf('Optimal K* = %d | Isolated Set 0 = %.2f%%\n', ...
        res.best_K, 100 * mean(res.labels == 0));
disp(res.eval_table);
```

---

## Data Availability

All core CFDC algorithms, synthetic benchmark generators, and plotting scripts are openly provided in this repository. The full raw underground SIROVISION photogrammetric dataset (16,779 discontinuities across 33 drift windows) is subject to commercial confidentiality agreements with the mining operator and is available from the corresponding author upon reasonable request.

---

## Citation

If you use this code in your research, please cite the accompanying article (and the Zenodo software archive once published):

```bibtex
@article{Yan_Wang_CFDC_2026,
  title   = {A Stepwise Decoupled Correction--Fusion--Denoising Clustering Model for Underground Photogrammetric Discontinuities: Methodological Validation and Geological--Metallogenic--Engineering Implications},
  author  = {Yan, Peng and Wang, Chen},
  journal = {Earth Science Informatics},
  year    = {2026},
  note    = {Submitted}
}
```

---

## License

This project is released under the [MIT License](LICENSE).
