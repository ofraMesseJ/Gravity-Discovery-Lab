# Gravity Discovery Lab — ofraMesseJ Promoted Candidates & Verified Survivors

- **Publisher:** **ofraMesseJ** ([oframessej.com](https://oframessej.com) | `research@oframessej.com` | Monograph `MON-05`)
- **Compiled Monograph:** `paper/ofraMesseJ_Gravity_Discovery_Monograph_2026.pdf`
- **Publication Bundles:** `dist/ofraMesseJ_arXiv_submission.tar.gz`, `dist/ofraMesseJ_Zenodo_reproducibility_v1.zip`

## Research-Grade Promoted Candidates (Round 3 + Real-Data & Curved-Spacetime Validation)
- **Manuscript (LaTeX / Overleaf / arXiv):** `paper/main.tex` & `paper/references.bib` (10 INSPIRE-HEP-verified BibTeX entries)
- **Preprint (Markdown):** `paper/MANUSCRIPT.md`
- **Frontier 1 (`HDPMG` / `MEM-014-33358b92`):** 175-galaxy SPARC RAR RMS = `0.19425 dex` (`chi2_nu = 1.424`), Saturn `|Delta g/g_N| = 3.02e-11`, 297 GWOSC O1–O4 events `|delta_phi| < 1.19e-15 rad`, Bullet-Cluster wake offset = `95.0 kpc` -> `paper/results/study1_hdpmg_sparc_gwosc.json`
- **Frontier 2 (`PV-DP-MAG` / `MAG-010-296a64b1`):** SymPy `11x11` Bianchi-I ADM curved-spacetime ghost-free (`rank=9`, `8` DOFs), dual Proca modes `m_hat^2 = [2.0376, 7.2149]`, Eöt-Wash `lambda_max = 97.264 um` (`M_*,min = 0.7553 meV`), parity-violating `|g_V g_A| = 0.049575` -> `paper/results/study2_pv_dp_mag_theorem.json`
- **Frontier 3 (`DSC-003-c8e35ceb`):** `L=4..16` (`N=64..4,096` nodes) intensive scaling -> `d_s(UV=1.6748 -> IR=4.2077)`, `Delta d / d_0 = 0.5972`, `4,096`-node propagator `eta = 1.7172` (vs. 3D torus `1.0836`) -> `paper/results/study3_discrete_4d_scaling.json`

---

Candidates below survived symbolic frame-collapse checks, 4D Minkowski Proca tachyon/Bianchi audits, causal/ghost stability audits, graph-null comparisons, and INSPIRE-HEP literature deduplication.

## Sweep Comparison Summary

| Sweep | Frontier | Generated | Survived | Killed / Skipped |
| :--- | :--- | ---: | ---: | ---: |
| Seed-2026 Bootstrap (60) | `memory_gravity` | 20 | 11 | 9 |
| Seed-2026 Bootstrap (60) | `metric_affine_hybrid` | 20 | 4 | 16 |
| Seed-2026 Bootstrap (60) | `discrete_spacetime` | 20 | 0 | 20 |
| Seed-2027 Round 1 Re-Audited (150) | `memory_gravity` | 50 | 24 | 26 |
| Seed-2027 Round 1 Re-Audited (150) | `metric_affine_hybrid` | 50 | 7 | 43 |
| Seed-2027 Round 1 Re-Audited (150) | `discrete_spacetime` | 50 | 0 | 50 |
| Seed-3001 Round 2 Evolved (150) | `memory_gravity` | 50 | 36 | 14 |
| Seed-3001 Round 2 Evolved (150) | `metric_affine_hybrid` | 50 | 6 | 44 |
| Seed-3001 Round 2 Evolved (150) | `discrete_spacetime` | 50 | 9 | 41 |

## Seed-3001 Round 2 Verified Novel Survivors (`experiments/survivors.json`)

| Rank | ID | Frontier | Score | INSPIRE Hits | Key Physics / Expression |
| ---: | :--- | :--- | ---: | ---: | :--- |
| 1 | `MAG-039-6e87eda3` | `metric_affine_hybrid` | 100.00 | 0 | `m_hat^2=[0.67474, 25.49977]` ; `(1.0)*R + (2.459)*S_dot_Q + (0.842)*Kin_Cross_TQ + (2.342)*R_T_dot_Q + (-0.827)*S_dot_Qt + (1.828)*Kin_T + (-0.613)*Qt_sq + (-2.577)*Q_sq + (0.589)*Kin_Q` |
| 2 | `MEM-011-f630234a` | `memory_gravity` | 98.73 | 0 | `-0.85105213/(s + 1.406)**0.8 + (1.112*s + 2.130592)/(s + 1.916)**2` |
| 3 | `MEM-046-942b649e` | `memory_gravity` | 92.40 | 0 | `(-0.26*s - 0.11908)/((s + 0.458)**2 + 0.657721) + 0.855518153/(s + 1.52)**0.315` |
| 4 | `MEM-042-86524666` | `memory_gravity` | 92.08 | 0 | `(0.209*s + 0.346731)/((s + 1.659)**2 + 9.320809) - 0.2626155/(s + 0.62)**0.496` |
| 5 | `MEM-001-dd5f9c44` | `memory_gravity` | 91.54 | 0 | `(0.948*s + 2.259084)/((s + 2.383)**2 + 3.481956) + 0.811115276/(s + 1.898)**0.796` |
| 6 | `MEM-040-ba77e48f` | `memory_gravity` | 90.69 | 0 | `(-0.304*s - 0.704064)/(s + 2.316)**2 + (0.378*s + 0.576828)/(s + 1.526)**2 + 1.16360255/(s + 1.69)**0.827` |
| 7 | `MEM-026-6fb2f4d5` | `memory_gravity` | 89.87 | 0 | `(-0.198*s - 0.55044)/((s + 2.78)**2 + 15.992001) + (0.425*s + 0.2108)/((s + 0.496)**2 + 12.327121)` |
| 8 | `MEM-000-4a2b2543` | `memory_gravity` | 89.27 | 0 | `(0.093*s + 0.255006)/((s + 2.742)**2 + 1.630729) + (0.3*s + 0.1569)/((s + 0.523)**2 + 15.21)` |
| 9 | `MEM-009-a2455dee` | `memory_gravity` | 89.24 | 0 | `1.056632884/(s + 1.583)**0.431 + (1.132*s + 2.561716)/((s + 2.263)**2 + 3.489424)` |
| 10 | `MEM-013-ca3eef58` | `memory_gravity` | 88.79 | 0 | `(0.594*s + 1.310958)/((s + 2.207)**2 + 1.2321) + 1.28979466/(s + 1.779)**0.339` |
| 11 | `MEM-044-dd8c4d35` | `memory_gravity` | 88.72 | 0 | `(-0.174*s - 0.41499)/(s + 2.385)**2 + (0.562*s + 0.41869)/((s + 0.745)**2 + 0.994009) + 1.623788362/(s + 1.883)**0.622` |
| 12 | `MEM-010-a94ce414` | `memory_gravity` | 88.36 | 0 | `(-0.293*s - 0.452685)/((s + 1.545)**2 + 10.010896) - 0.37769563/(s + 0.723)**0.153 + (1.101*s + 0.650691)/((s + 0.591)**2 + 15.460624)` |
| 13 | `MEM-012-203dcddb` | `memory_gravity` | 88.15 | 0 | `(0.718*s + 0.506908)/((s + 0.706)**2 + 4.481689)` |
| 14 | `MEM-024-92a76fe6` | `memory_gravity` | 88.03 | 0 | `(0.419*s + 1.158116)/((s + 2.764)**2 + 12.581209) + (0.436*s + 0.326128)/((s + 0.748)**2 + 5.683456)` |
| 15 | `MEM-003-a255678e` | `memory_gravity` | 88.02 | 0 | `0.129045256/(s + 1.476)**0.419` |
| 16 | `MEM-031-7c08905c` | `memory_gravity` | 87.08 | 0 | `(-0.45*s - 1.3059)/((s + 2.902)**2 + 8.862529) + (-0.209*s - 0.454157)/((s + 2.173)**2 + 0.041616)` |
| 17 | `MEM-005-9056055f` | `memory_gravity` | 86.74 | 0 | `(0.689*s + 1.293942)/((s + 1.878)**2 + 14.945956) + (0.988*s + 2.391948)/((s + 2.421)**2 + 13.315201)` |
| 18 | `MEM-014-1d749942` | `memory_gravity` | 85.99 | 0 | `(0.793*s + 2.313181)/((s + 2.917)**2 + 7.496644) + (0.974*s + 0.84738)/((s + 0.87)**2 + 7.219969)` |
| 19 | `MEM-027-8f8525a1` | `memory_gravity` | 85.96 | 0 | `0.150971736/(s + 0.505)**0.756` |
| 20 | `MEM-006-175e5fb1` | `memory_gravity` | 85.76 | 0 | `0.3253085/(s + 1.31)**0.698` |
| 21 | `MEM-033-8b56eb86` | `memory_gravity` | 85.64 | 0 | `(0.817*s + 2.380738)/((s + 2.914)**2 + 0.055225)` |
| 22 | `MAG-009-1ad50260` | `metric_affine_hybrid` | 85.00 | 0 | `m_hat^2=[1.05813]` ; `(1.0)*R + (-0.304)*S_dot_Qt + (0.4)*R_T_dot_Q + (-0.591)*T_dot_Q + (-1.085)*Nieh_Yan + (1.078)*Kin_T + (-0.418)*Q_dot_Qt + (-1.034)*Qt_sq` |
| 23 | `MEM-041-00a47cd3` | `memory_gravity` | 84.81 | 0 | `(0.777*s + 0.37296)/(s + 0.48)**2 + 1.819175248/(s + 1.931)**0.252` |
| 24 | `MEM-036-19a820c8` | `memory_gravity` | 84.77 | 0 | `(-0.6*s - 1.08)/((s + 1.8)**2 + 1.216609)` |
| 25 | `MEM-043-2c8ae449` | `memory_gravity` | 84.20 | 0 | `(0.137*s + 0.243723)/((s + 1.779)**2 + 2.729104) + (0.624*s + 1.059552)/(s + 1.698)**2` |
| 26 | `MEM-002-eb8a04b8` | `memory_gravity` | 83.57 | 0 | `(0.3*s + 0.8172)/((s + 2.724)**2 + 3.297856) + (1.094*s + 3.011782)/(s + 2.753)**2` |
| 27 | `MEM-032-c74c5b05` | `memory_gravity` | 81.78 | 0 | `(-0.471*s - 1.3659)/((s + 2.9)**2 + 15.816529) + (0.363*s + 0.174603)/(s + 0.481)**2` |
| 28 | `MEM-018-39a0b449` | `memory_gravity` | 81.22 | 0 | `-0.516407976/(s + 1.732)**0.847` |
| 29 | `MEM-045-b9b04374` | `memory_gravity` | 80.94 | 0 | `-0.502038592/(s + 1.941)**0.629` |
| 30 | `MEM-038-ea83266b` | `memory_gravity` | 80.84 | 0 | `-0.397371393/(s + 1.249)**0.793` |
| 31 | `MAG-005-d705fe09` | `metric_affine_hybrid` | 80.00 | 0 | `m_hat^2=[4.62704]` ; `(1.0)*R + (1.155)*S_dot_Q + (-1.112)*R_T_dot_Q + (0.725)*T_sq + (0.839)*Kin_T + (1.436)*Q_sq + (-0.355)*Q_dot_Qt` |
| 32 | `MAG-011-5183c7b5` | `metric_affine_hybrid` | 80.00 | 0 | `m_hat^2=[2.21552]` ; `(1.0)*R + (-0.669)*S_dot_Q + (-1.332)*S_dot_Qt + (-1.337)*Q_sq + (1.091)*Kin_Q` |
| 33 | `MEM-007-5031bc17` | `memory_gravity` | 78.90 | 0 | `(-0.173*s - 0.149126)/((s + 0.862)**2 + 2.725801) + (0.071*s + 0.087543)/((s + 1.233)**2 + 5.322249) - 0.65740057/(s + 1.254)**0.418` |
| 34 | `DSC-047-0fdc20a7` | `discrete_spacetime` | 77.59 | 0 | `d_s=3.4981 (UV 1.7619), delta_d=3` ; `{"curvature_rewire_bias": -1.405, "triangle_birth_threshold": 4.728, "high_degree_prune_prob": 0.246, "steps": 22, "estimator_v": 2}` |
| 35 | `MEM-035-0a1f5685` | `memory_gravity` | 77.07 | 0 | `1.690274124/(s + 0.908)**0.816` |
| 36 | `DSC-041-f2fee8e1` | `discrete_spacetime` | 76.86 | 0 | `d_s=3.4517 (UV 1.751), delta_d=3` ; `{"curvature_rewire_bias": -0.747, "triangle_birth_threshold": 0.3, "high_degree_prune_prob": 0.649, "steps": 22, "estimator_v": 2}` |
| 37 | `DSC-002-83a24185` | `discrete_spacetime` | 76.83 | 0 | `d_s=3.446 (UV 1.7505), delta_d=3` ; `{"curvature_rewire_bias": -0.203, "triangle_birth_threshold": 1.334, "high_degree_prune_prob": 0.576, "steps": 22, "estimator_v": 2}` |
| 38 | `DSC-043-ce363c2c` | `discrete_spacetime` | 76.54 | 0 | `d_s=3.4311 (UV 1.755), delta_d=3` ; `{"curvature_rewire_bias": -0.744, "triangle_birth_threshold": 2.02, "high_degree_prune_prob": 0.02, "steps": 22, "estimator_v": 2}` |
| 39 | `DSC-030-cea8eec3` | `discrete_spacetime` | 75.24 | 0 | `d_s=3.3455 (UV 1.7399), delta_d=3` ; `{"curvature_rewire_bias": -0.254, "triangle_birth_threshold": 0.818, "high_degree_prune_prob": 0.364, "steps": 22, "estimator_v": 2}` |
| 40 | `MEM-004-9f8b564f` | `memory_gravity` | 73.87 | 0 | `3.769411338/(s + 0.625)**0.214` |
| 41 | `MEM-047-2236838b` | `memory_gravity` | 73.16 | 0 | `(-0.553*s - 0.31521)/((s + 0.57)**2 + 4.601025) + (0.716*s + 0.393084)/(s + 0.549)**2` |
| 42 | `MEM-021-cd4b27fa` | `memory_gravity` | 72.94 | 0 | `1.71071238/(s + 0.21)**0.783` |
| 43 | `MAG-030-0b598e9e` | `metric_affine_hybrid` | 72.00 | 0 | `m_hat^2=[1.62676]` ; `(1.0)*R + (0.362)*T_dot_Qt + (-1.163)*R_T_dot_Q + (1.822)*S_sq + (1.076)*Kin_T + (-1.571)*Q_sq` |
| 44 | `MAG-040-4da24aef` | `metric_affine_hybrid` | 72.00 | 0 | `m_hat^2=[8.30196]` ; `(1.0)*R + (2.234)*T_dot_Q + (0.563)*R_T_dot_Q + (-1.049)*Q_dot_Qt + (0.682)*Kin_Q + (-1.039)*S_sq` |
| 45 | `MEM-037-38a79fea` | `memory_gravity` | 71.96 | 0 | `1.523357922/(s + 0.122)**0.854` |
| 46 | `MEM-025-695c5528` | `memory_gravity` | 71.60 | 0 | `-0.509241987/(s + 0.83)**0.503` |
| 47 | `DSC-048-3fc91008` | `discrete_spacetime` | 68.83 | 0 | `d_s=3.4551 (UV 1.756), delta_d=2` ; `{"curvature_rewire_bias": -0.726, "triangle_birth_threshold": 2.504, "high_degree_prune_prob": 0.15, "steps": 22, "estimator_v": 2}` |
| 48 | `DSC-039-dd47e31b` | `discrete_spacetime` | 67.76 | 0 | `d_s=3.3844 (UV 1.7481), delta_d=2` ; `{"curvature_rewire_bias": -1.358, "triangle_birth_threshold": 1.283, "high_degree_prune_prob": 0.7, "steps": 22, "estimator_v": 2}` |
| 49 | `MEM-048-6c6fd1b3` | `memory_gravity` | 66.95 | 0 | `-0.83545616/(s + 1.383)**0.64` |
| 50 | `DSC-023-23e82e4b` | `discrete_spacetime` | 60.20 | 0 | `d_s=2.8333 (UV 1.6492), delta_d=2` ; `{"curvature_rewire_bias": 0.132, "triangle_birth_threshold": 0.881, "high_degree_prune_prob": 0.606, "steps": 22, "estimator_v": 2}` |
| 51 | `DSC-024-948b751f` | `discrete_spacetime` | 58.44 | 0 | `d_s=2.6503 (UV 1.5932), delta_d=2` ; `{"curvature_rewire_bias": 0.025, "triangle_birth_threshold": 1.836, "high_degree_prune_prob": 0.612, "steps": 22, "estimator_v": 2}` |

## Round 2 Frontier Champions — Falsifiable Anomaly Predictions & Observational Bounds

### Rank #1: `MAG-039-6e87eda3` (`metric_affine_hybrid`, score `100.0`)

- **SymPy 4D Ricci Check:** `L_R_vec = -11*Q**2/72 + 2*Q*Qt/9 + 2*Q*T/3 + Qt**2/18 - 2*Qt*T/3 + S**2/24 - 2*T**2/3 | proj_shift_residual = 0`
- **SymPy Schur Effective Mass Matrix `M_eff`:** `[['11.3435660000000', '4.18856300000000'], ['4.18856300000000', '2.91087600000000']]`
- **Proca Eigenmodes (`m_hat^2`):** `[(0.674738, False), (25.499775, False)]` (tachyonic = `False`)
- **Eot-Wash / Cassini PPN:** `alpha_dom = 0.0891`, `lambda_max = 105.539 um`, `M_*,min = 0.3703 meV`, Cassini `|gamma - 1|` (Planck) = `0.000e+00` (passes = `True`)
- **Artifacts:** `experiments/MAG-039-6e87eda3/anomaly_report.json`, `experiments/MAG-039-6e87eda3/yukawa_bounds.png`

### Rank #2: `MEM-011-f630234a` (`memory_gravity`, score `98.73`)

- **Kernel Type:** `fractional_prony`
- **GWTC 400 Mpc Astro Benchmark (`Omega_* = 1e-16 rad/s`):** max aligned dephasing = `1.9048e+03 rad`, `|v_g(100 Hz)/c - 1|` = `1.203e-16`, killed at 3-sigma = `True`
- **3-Sigma LIGO/GWTC Bound:** `Omega_*,max = 1.0000e-18 rad/s` (max dephasing at floor = `47.85 rad`)
- **Galactic Rotation-Curve Mimicry (`omega_gal = 1e-15 rad/s`):** `v_circ / v_Newton` = `1.00052`, static IR `G_eff/G_N` = `1.07252`
- **Ringdown Tail:** `anomalous_fractional_power_law` — `t^(-1.800) * exp(-1.406*Omega_* * t) vs GR t^-3`
- **Artifacts:** `experiments/MEM-011-f630234a/anomaly_report.json`, `experiments/MEM-011-f630234a/gw_dispersion.png`

### Rank #34: `DSC-047-0fdc20a7` (`discrete_spacetime`, score `77.59`)

- **Lattice Scale:** `8x8x8 (512 nodes)` across 5 seeds
- **Defect Contraction Scaling:** `d0=4 -> delta=0.6+/-0.49, d0=6 -> delta=1.8+/-0.4, d0=8 -> delta=3.4+/-0.49, d0=12 -> delta=6.4+/-0.49` (monotonic = `True`)
- **Spectral Dimension Flow:** `d_s(UV, tau~1) = 1.8322` -> `d_s(IR peak) = 4.3226` (RW slope = `3.1087`, UV->IR increase = `True`)
- **Artifacts:** `experiments/DSC-047-0fdc20a7/anomaly_report.json`, `experiments/DSC-047-0fdc20a7/discrete_scaling.png`

