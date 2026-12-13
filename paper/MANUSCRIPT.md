# Automated Symbolic-Numerical Falsification Across Three Modified-Gravity Frontiers

- **Author / Publisher:** **ofraMesseJ** — Foundational Models for Physical Reality (FMPR) & Neuro-Symbolic Physics Division ([oframessej.com](https://oframessej.com))
- **Contact:** `research@oframessej.com` | **Date:** December 13, 2026 | **Monograph:** `MON-05`
- **Monograph Web Page:** [oframessej.com/monographs/gravity-discovery-lab.html](https://oframessej.com/monographs/gravity-discovery-lab.html)
- **GitHub Repository:** [github.com/ofraMesseJ/Gravity-Discovery-Lab](https://github.com/ofraMesseJ/Gravity-Discovery-Lab)
- **Compiled PDF:** [ofraMesseJ_Gravity_Discovery_Monograph_2026.pdf](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/ofraMesseJ_Gravity_Discovery_Monograph_2026.pdf)
- **LaTeX & Bundles:** [main.tex](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/main.tex), [references.bib](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/references.bib), [dist/ofraMesseJ_arXiv_submission.tar.gz](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/dist/ofraMesseJ_arXiv_submission.tar.gz), [dist/ofraMesseJ_Zenodo_reproducibility_v1.zip](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/dist/ofraMesseJ_Zenodo_reproducibility_v1.zip)

## Abstract
Across 450 automatically generated gravitational theory candidates (60 bootstrap, 150 Round 1/2, and 240 Round 3 evolved models), our symbolic-numerical pipeline (`frontier_generator.py` -> `equivalence_killer.py` -> `anomaly_predictor.py` -> `research_grade_validator.py`) isolated and elevated three research-grade candidates across all three frontiers:

1. **Horizon-Decohered Prony Memory Gravity (HDPMG):** Fits the **175-galaxy SPARC catalog** (`3,389` radial points) with RAR scatter **`0.19425 dex`** and median per-galaxy `chi2_nu = 1.424` (vs. `0.53069 dex` / `12.572` for Newtonian baryons and `0.52362 dex` for unscreened linear Prony memory `MEM-014-33358b92`), satisfies **Cassini/Pitjeva Saturn ephemerides** (`|Delta g / g_N| = 3.016e-11 < 1e-10`), passes **297 distance-measured GWOSC O1–O4 events** (`|delta_phi| < 1.19e-15 rad`, `|c_GW/c - 1| = 6.88e-37`), and predicts a **`95.0 kpc` Bullet-Cluster causal memory wake offset**.
2. **Parity-Violating Dual-Proca Metric-Affine Gravity (`MAG-010-296a64b1`):** Exact `11x11` SymPy anisotropic Bianchi-I ADM proof shows that eliminating `R*(T.Q)` preserves primary Proca constraints `Pi^0_T = Pi^0_Q = 0` (`rank = 9` vs. Boulware-Deser `rank = 10`, leaving `8` ghost-free curved-spacetime DOFs) with two massive spin-1 modes (`m_hat^2 = 2.0376, 7.2149`), bounded by **Eöt-Wash** at `lambda_max = 97.264 um` (`M_*,min = 0.7553 meV`) and predicting a parity-violating Dirac spin coupling `|g_V g_A| = 0.049575`.
3. **Emergent 4D Discrete Forman-Ricci Flow (`DSC-003-c8e35ceb`):** Intensive finite-size continuum scaling from `L=4` (`64` nodes) to `L=16` (`4,096` nodes) yields stable UV-to-IR spectral dimension flow `d_s(1.0) = 1.6748 -> d_s^IR = 4.2077 +/- 0.0166`, fractional defect attraction `Delta d / d_0 = 0.5972 +/- 0.0196`, and an upward-shifted `4,096`-node Euclidean massless propagator `G_E(r) ~ r^-eta` with `eta = 1.7172 +/- 0.0921` (vs. `eta_ctrl = 1.0836` on the 3D torus).

---

## Study I — HDPMG vs. 175 SPARC Galaxies, Solar System, GWOSC O1–O4 & Bullet Cluster

- **Source Data:** [SPARC_MassModels_Lelli2016c.mrt](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/data/SPARC_MassModels_Lelli2016c.mrt) (`175` galaxies, `3,389` points with `V_bar^2 > 0`), [GWOSC_allevents.json](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/data/GWOSC_allevents.json) (`671` total entries, `297` unique events with `luminosity_distance > 0` up to `9,000 Mpc`).
- **Fitted Universal Parameters:** `a0 = 4.8606e-10 m/s^2`, `kappa_m = 0.54292`, `Omega_* = 1e-15 rad/s`.

| Model (Fixed `Y_disk=0.50, Y_bul=0.70`) | RAR RMS [dex] | Global `chi2_nu (10% sys)` | Median Galaxy `chi2_nu (10% sys)` |
| :--- | ---: | ---: | ---: |
| Newtonian Baryons Only | 0.53069 | 13.086 | 12.572 |
| Unscreened Linear Prony (`MEM-014-33358b92`) | 0.52362 | 12.815 | 12.253 |
| Static RAR / MOND Baseline | 0.19886 | 3.211 | 1.579 |
| **Covariant HDPMG** | **0.19425** | **2.857** | **1.424** |

- **Solar System Screening:** Mercury `8.19e-17`, Earth `3.65e-15`, Saturn `3.02e-11` (passes Cassini/Pitjeva `< 1e-10`).
- **Bullet-Cluster Wake:** Shocked X-ray gas peaks at `105.0 kpc`; retarded memory wake peaks at `200.0 kpc` (**`95.0 kpc` offset**).
- **Figure:** [fig1_hdpmg_sparc_wake.png](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/figures/fig1_hdpmg_sparc_wake.png) | **JSON:** [study1_hdpmg_sparc_gwosc.json](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/results/study1_hdpmg_sparc_gwosc.json)

---

## Study II — SymPy 11x11 Bianchi-I ADM Theorem & `MAG-010-296a64b1`

- **Curved-Spacetime ADM Proof:** On anisotropic Bianchi-I, `rank(K_Bianchi)` is `9` when `R_T_dot_Q = 0` (`Pi^0_T = 0`, `Pi^0_Q = 0`, `8` healthy curved-spacetime DOFs) and jumps to `10` with a Boulware-Deser ghost when `R_T_dot_Q != 0`.
- **Champion `MAG-010-296a64b1`:** `m_hat^2 = [2.037648, 7.214948]`, `alpha_MM = [0.002659, 0.106471]`, `|g_V g_A| = [0.001287, 0.049575]`, Eöt-Wash bound `lambda_max = 97.264 um` (`M_*,min = 0.7553 meV`).
- **Figure:** [fig2_pv_mag_exclusion.png](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/figures/fig2_pv_mag_exclusion.png) | **JSON:** [study2_pv_dp_mag_theorem.json](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/results/study2_pv_dp_mag_theorem.json)

---

## Study III — Intensive Continuum Scaling ($N = 64 \to 4,096$) of `DSC-003-c8e35ceb`

| $L$ ($N$ nodes) | $\Delta d / d_0$ | $d_s^{\mathrm{UV}}$ ($\tau=1$) | $d_s^{\mathrm{IR}}$ peak | $d_H$ |
| ---: | ---: | ---: | ---: | ---: |
| 4 (64) | 0.5000 +/- 0.0000 | 1.6732 | 3.5629 +/- 0.0426 | 1.8072 |
| 8 (512) | 0.5333 +/- 0.0408 | 1.6756 | 4.1691 +/- 0.0349 | 2.5838 |
| 12 (1,728) | 0.6000 +/- 0.0416 | 1.6757 | 4.2089 +/- 0.0130 | 2.8257 |
| 16 (4,096) | 0.5972 +/- 0.0196 | 1.6748 | 4.2077 +/- 0.0166 | 2.9410 |

- **`4,096`-Node Propagator $G_E(r)\propto r^{-\eta}$:** Evolved `eta = 1.7172 +/- 0.0921` vs. 3D torus control `eta_ctrl = 1.0836`.
- **`L=12` Phase Diagram (`bias`):** `-1.4 -> d_s^IR=4.2153, delta=0.5556`; `-0.7 -> 4.2175, 0.5556`; `0.0 -> 3.3515, 0.4444`; `+0.7 -> 2.8415, 0.0556`; `+1.4 -> 2.8415, 0.0556`.
- **Figure:** [fig3_discrete_4d_emergence.png](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/figures/fig3_discrete_4d_emergence.png) | **JSON:** [study3_discrete_4d_scaling.json](file:///c:/Users/jesse/Desktop/Google%20Projects/Discoveries/paper/results/study3_discrete_4d_scaling.json)
