<p align="center">
  <a href="https://oframessej.com/monographs/gravity-discovery-lab.html">
    <img src="./assets/brand/social-Gravity-Discovery-Lab.png" alt="ofraMesseJ Monograph MON-05 — Gravity Discovery Lab" width="100%" />
  </a>
</p>

# Automated Symbolic-Numerical Falsification Across Three Modified-Gravity Frontiers

**ofraMesseJ Research Monograph `MON-05`** · *Foundational Models for Physical Reality (FMPR) & Neuro-Symbolic Physics Division*

[![CI Verification](https://github.com/ofraMesseJ/Gravity-Discovery-Lab/actions/workflows/verify.yml/badge.svg)](https://github.com/ofraMesseJ/Gravity-Discovery-Lab/actions/workflows/verify.yml)
[![Read PDF](https://img.shields.io/badge/Read_Full_Paper-PDF-E8A838?style=flat-square&labelColor=08080A)](./paper/ofraMesseJ_Gravity_Discovery_Monograph_2026.pdf)
[![Web Monograph](https://img.shields.io/badge/Web_Monograph-oframessej.com-F4F1EA?style=flat-square&labelColor=08080A)](https://oframessej.com/monographs/gravity-discovery-lab.html)
[![DOI](https://img.shields.io/badge/MON--05_DOI-10.5281%2Fzenodo.25154008-4EA876?style=flat-square&labelColor=08080A)](https://doi.org/10.5281/zenodo.25154008)
[![MON-06 DOI](https://img.shields.io/badge/MON--06_DOI-10.5281%2Fzenodo.25159000-4EA876?style=flat-square&labelColor=08080A)](https://doi.org/10.5281/zenodo.25159000)
[![License: MIT](https://img.shields.io/badge/License-MIT-B87814?style=flat-square&labelColor=08080A)](./LICENSE)

## Abstract

Across **450 automatically generated gravitational theory candidates** (60 bootstrap, 150 Round 1/2, and 240 Round 3 evolved models), the **ofraMesseJ Gravity Discovery Lab** pipeline (`frontier_generator.py` → `equivalence_killer.py` → `anomaly_predictor.py` → `research_grade_validator.py`) subjects modified-gravity proposals to symbolic frame-collapse elimination, curved-spacetime Arnowitt–Deser–Misner (ADM) Hamiltonian ghost audits, live INSPIRE-HEP literature deduplication, and real astrophysical data constraints—isolating three research-grade candidates across all three frontiers:

| Frontier | Promoted Candidate | Key Theoretical & Empirical Benchmarks | Artifacts |
| :--- | :--- | :--- | :--- |
| **1. Causal Memory Gravity** | **HDPMG** (`MEM-014-33358b92`) | **175 SPARC galaxies** (`3,389` pts): RAR RMS `0.19425 dex`, median $\chi^2_\nu = 1.424$ (vs. `0.53069 dex` / `12.572` Newtonian); **Cassini/Pitjeva Saturn** $|\Delta g/g_N| = 3.02\times 10^{-11} < 10^{-10}$; **297 GWOSC O1–O4** events $|\delta\phi|<1.19\times 10^{-15}\text{ rad}$; **$95.0\text{ kpc}$** Bullet-Cluster causal memory wake offset. | [Study I JSON](./paper/results/study1_hdpmg_sparc_gwosc.json) |
| **2. Metric-Affine Hybrids** | **PV-DP-MAG** (`MAG-010-296a64b1`) | Exact **$11\times 11$ SymPy Bianchi-I ADM theorem**: eliminating $R(T_\mu Q^\mu)$ preserves $\Pi^0_T\equiv\Pi^0_Q\equiv 0$ (`rank=9`, `8` ghost-free DOFs vs. `rank=10` Boulware–Deser ghost); $\hat{m}^2 = [2.0376, 7.2149]$; **Eöt-Wash** $\lambda_{\max} = 97.264\,\mu\text{m}$ ($M_{*,\min} = 0.7553\text{ meV}$); parity-violating spin coupling $|g_V g_A| = 0.049575$. | [Study II JSON](./paper/results/study2_pv_dp_mag_theorem.json) |
| **3. Discrete Quantum Geometry** | **Negative Forman-Ricci Flow** (`DSC-003-c8e35ceb`) | Intensive finite-size scaling $L=4 \to 16$ (**`64` $\to$ `4,096` nodes**): $d_s^{\text{UV}}(1.0)=1.6748 \to d_s^{\text{IR}} = 4.2077 \pm 0.0166$; defect contraction $\Delta d/d_0 = 0.5972 \pm 0.0196$; $4,096$-node Euclidean propagator $G_E(r)\propto r^{-\eta}$ with $\eta = 1.7172 \pm 0.0921$ (vs. 3D torus `1.0836`). | [Study III JSON](./paper/results/study3_discrete_4d_scaling.json) |

## Phase II (`MON-06`) — Peer-Review Hardening & Blind Out-of-Sample Validation

- **Compiled Monograph PDF:** [`phase2/paper/ofraMesseJ_MON_06_Gravity_Phase_II_2026.pdf`](./phase2/paper/ofraMesseJ_MON_06_Gravity_Phase_II_2026.pdf)
- **Web Monograph & Reader:** [`https://oframessej.com/monographs/gravity-discovery-lab-phase-ii.html`](https://oframessej.com/monographs/gravity-discovery-lab-phase-ii.html)
- **Official Zenodo DOI:** [`10.5281/zenodo.25159000`](https://doi.org/10.5281/zenodo.25159000)
- **Covariant `cHDPMG` + Blind 50/50 SPARC MCMC & External Gaia DR2 Milky Way:** [`phase2/results/studyA_hdpmg_covariant_mcmc.json`](./phase2/results/studyA_hdpmg_covariant_mcmc.json) (`R_hat = 1.0028`, blind SPARC RAR `0.11744 dex` vs. MOND `0.11685 dex` & NFW `0.12290 dex`, Cassini Saturn `|dg/g|_95% = 1.16e-11 < 1e-10`; Gaia DR2 Milky Way `32.95 km/s` vs. Newtonian `84.41 km/s`).
- **18×18 Inhomogeneous 3+1 ADM `PV-DP-MAG` Proof & Spin Predictions:** [`phase2/results/studyB_pv_dp_mag_adm3p1.json`](./phase2/results/studyB_pv_dp_mag_adm3p1.json) (`rank = 12` / `8` DOFs across 5 curved configs at `alpha_RTQ = 0` vs. `rank = 13` BD ghost; luminal hyperbolicity; ARIADNE `Lambda_UV` reach `5.22e8 GeV` at `M_* = 1 meV`).

## Publication Artifacts

- **Compiled Monograph PDF:** [`paper/ofraMesseJ_Gravity_Discovery_Monograph_2026.pdf`](./paper/ofraMesseJ_Gravity_Discovery_Monograph_2026.pdf)
- **Web Monograph & Reader:** [`https://oframessej.com/monographs/gravity-discovery-lab.html`](https://oframessej.com/monographs/gravity-discovery-lab.html)
- **LaTeX Source & INSPIRE-HEP BibTeX:** [`paper/main.tex`](./paper/main.tex), [`paper/references.bib`](./paper/references.bib)
- **Markdown Preprint:** [`paper/MANUSCRIPT.md`](./paper/MANUSCRIPT.md)
- **arXiv & Zenodo Release Bundles:** Attached to [GitHub Releases](https://github.com/ofraMesseJ/Gravity-Discovery-Lab/releases) (`ofraMesseJ_arXiv_submission.tar.gz`, `ofraMesseJ_Zenodo_reproducibility_v1.zip`)

## Figures

| Frontier 1 — SPARC, GWOSC & Bullet-Cluster Wake | Frontier 2 — Eöt-Wash & Spin Fifth-Force Bounds | Frontier 3 — 4,096-Node Continuum Scaling |
| :---: | :---: | :---: |
| ![Study 1](./paper/figures/fig1_hdpmg_sparc_wake.png) | ![Study 2](./paper/figures/fig2_pv_mag_exclusion.png) | ![Study 3](./paper/figures/fig3_discrete_4d_emergence.png) |

## Reproducing From Scratch

```powershell
python -m venv .venv
& ".\.venv\Scripts\python.exe" -m pip install -r requirements-lock.txt
& ".\.venv\Scripts\python.exe" generators/frontier_generator.py --frontier all --count 80 --seed 4001 --evolve --out experiments/candidates.json
& ".\.venv\Scripts\python.exe" verifiers/equivalence_killer.py --in experiments/candidates.json --out experiments/survivors.json --dead-ends DEAD_ENDS.md
& ".\.venv\Scripts\python.exe" verifiers/research_grade_validator.py
```

## Citation

> ofraMesseJ FMPR & Neuro-Symbolic Physics Division (2026). *Automated Symbolic-Numerical Falsification Across Three Modified-Gravity Frontiers: Horizon-Decohered Causal Memory, Curved-Spacetime Ghost-Free Parity-Violating Metric-Affine Proca Hybrids, and Emergent 4D Discrete Forman-Ricci Geometry.* ofraMesseJ Technical Monograph MON-05. DOI: `10.5281/zenodo.25154008`. https://oframessej.com/monographs/gravity-discovery-lab.html

---
<sub>Part of the [**ofraMesseJ**](https://oframessej.com) Open Technical Archive · [Research &amp; Publications Desk](https://oframessej.com/#contact) · See [SECURITY.md](./SECURITY.md) for responsible disclosure.</sub>
