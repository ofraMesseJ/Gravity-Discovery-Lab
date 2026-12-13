#!/usr/bin/env python3
"""
Anomaly Predictor for Surviving Gravitational Physics Candidates.
Implements the `.agents/skills/anomaly-predict/SKILL.md` verification pipelines:
  1. Memory Gravity (MEM-*): LIGO/Virgo dispersion, GWTC dephasing, 3-sigma Omega_* bound & ringdown tails.
  2. Metric-Affine Hybrid (MAG-*): SymPy 4D Minkowski linearization, Schur complement, Yukawa & Cassini/Eot-Wash bounds.
  3. Discrete Spacetime (DSC-*): 8x8x8 (512-node) 5-seed scaling, defect separation monotonicity, UV->IR d_s(tau) flow.
"""
import argparse
import json
import math
import random
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import sympy as sp
from scipy.linalg import eigvalsh as scipy_eigvalsh

C_LIGHT = 299792458.0  # m/s
MPC_TO_M = 3.085677581491367e22  # m
AU_TO_M = 1.495978707e11  # m
HBAR_C_EV_M = 1.973269804e-7  # eV * m
M_PL_EV = 1.22089e28  # eV (reduced/Planck mass scale)


# =============================================================================
# FRONTIER 1: MEMORY GRAVITY ANOMALY PREDICTOR
# =============================================================================
def _eval_k_tilde_freq(terms: List[Dict[str, Any]], omegas: np.ndarray, omega_star: float) -> np.ndarray:
    """Evaluate K_tilde(-i * omega / Omega_*) across angular frequencies."""
    s_dimless = -1j * (omegas / omega_star)
    k_val = np.zeros_like(s_dimless, dtype=np.complex128)
    for t in terms:
        if t["kind"] == "fractional":
            k_val += (t["c"] * math.gamma(t["beta"])) / ((s_dimless + t["mu"]) ** t["beta"])
        elif t["kind"] == "prony":
            k_val += t["c"] * (s_dimless + t["alpha"]) / ((s_dimless + t["alpha"]) ** 2 + t["omega"] ** 2)
        elif t["kind"] == "delta_contact":
            k_val += t["c_inf"]
    return k_val


def _gw_dephasing_metrics(
    terms: List[Dict[str, Any]],
    freqs: np.ndarray,
    omega_star: float,
    d_l_m: float = 400.0 * MPC_TO_M,
) -> Dict[str, Any]:
    """Compute cancellation-free inspiral-aligned dephasing residual, attenuation, and GW170817 speed deviation."""
    omegas = 2.0 * np.pi * freqs
    k_tilde = _eval_k_tilde_freq(terms, omegas, omega_star)
    sqrt_1pk = np.sqrt(1.0 + k_tilde)
    delta_n_eff = -k_tilde / (sqrt_1pk * (1.0 + sqrt_1pk))
    raw_phi = (omegas / C_LIGHT) * np.real(delta_n_eff) * d_l_m
    attenuation = -(omegas / C_LIGHT) * np.imag(delta_n_eff) * d_l_m

    # Subtract linear phi_0 + 2*pi*f*dt_c over [20, 500] Hz (matched-filter coalescence degeneracy)
    fit_mask = (freqs >= 20.0) & (freqs <= 500.0)
    slope, intercept = np.polyfit(freqs[fit_mask], raw_phi[fit_mask], 1)
    aligned_phi = raw_phi - (slope * freqs + intercept)

    band_mask = (freqs >= 20.0) & (freqs <= 1000.0)
    max_aligned_rad = float(np.max(np.abs(aligned_phi[band_mask])))

    # Cancellation-free speed deviation at 100 Hz: |Re(sqrt(1 + K_tilde) - 1)|
    k_100 = _eval_k_tilde_freq(terms, np.array([2.0 * np.pi * 100.0]), omega_star)[0]
    delta_vg_100 = float(abs(np.real(k_100 / (1.0 + np.sqrt(1.0 + k_100)))))

    return {
        "aligned_phi": aligned_phi,
        "attenuation": attenuation,
        "max_aligned_rad": max_aligned_rad,
        "delta_vg_100": delta_vg_100,
    }


def predict_memory_anomaly(cand: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    cid = cand["id"]
    terms = cand["params"]["terms"]
    ktype = cand["params"]["kernel_type"]
    freqs = np.geomspace(10.0, 2000.0, 400)

    # Scan Omega_* in [1e-18, 1e4] rad/s to locate 3-sigma LIGO/GWTC bound (|delta_phi| <= 3 rad, |dv/c| <= 3e-15)
    omega_grid = np.geomspace(1e-18, 1e4, 240)
    max_phis = []
    dv_100s = []
    for om in omega_grid:
        m = _gw_dephasing_metrics(terms, freqs, float(om))
        max_phis.append(m["max_aligned_rad"])
        dv_100s.append(m["delta_vg_100"])
    max_phis_arr = np.array(max_phis)
    dv_100s_arr = np.array(dv_100s)

    # Note: K_tilde(-i*omega/Omega_*) grows as Omega_* increases (because omega/Omega_* shrinks toward IR!)
    # Check both directions: find largest contiguous allowed Omega_* or boundary where violation occurs
    allowed_mask = (max_phis_arr <= 3.0) & (dv_100s_arr <= 3e-15)
    if np.all(allowed_mask):
        omega_star_max = float(omega_grid[-1])
    elif not np.any(allowed_mask):
        omega_star_max = float(omega_grid[0])
    else:
        # Find transition index between allowed and excluded
        idx_allowed = np.where(allowed_mask)[0]
        idx_last = int(idx_allowed[-1])
        if idx_last + 1 < len(omega_grid):
            lo, hi = float(omega_grid[idx_last]), float(omega_grid[idx_last + 1])
            for _ in range(36):
                mid = math.sqrt(lo * hi)
                mm = _gw_dephasing_metrics(terms, freqs, mid)
                if mm["max_aligned_rad"] <= 3.0 and mm["delta_vg_100"] <= 3e-15:
                    lo = mid
                else:
                    hi = mid
            omega_star_max = lo
        else:
            omega_star_max = float(omega_grid[idx_last])

    # Evaluate at astrophysical horizon benchmark (1e-16 rad/s) and at 3-sigma boundary
    astro_benchmark = 1e-16
    m_astro = _gw_dephasing_metrics(terms, freqs, astro_benchmark)
    m_bound = _gw_dephasing_metrics(terms, freqs, omega_star_max)
    killed_by_gwtc_at_astro = bool(m_astro["max_aligned_rad"] > 3.0 or m_astro["delta_vg_100"] > 3e-15)

    # Ringdown late-time tail analysis
    frac_terms = [t for t in terms if t["kind"] == "fractional"]
    prony_terms = [t for t in terms if t["kind"] == "prony"]
    if frac_terms:
        beta_dom = min(t["beta"] for t in frac_terms)
        mu_dom = min(t["mu"] for t in frac_terms)
        tail_info = {
            "tail_regime": "anomalous_fractional_power_law",
            "power_law_exponent": round(-(1.0 + beta_dom), 4),
            "exponential_cutoff_rate_dimless": mu_dom,
            "comparison_to_gr_price_tail": f"t^({-(1.0 + beta_dom):.3f}) * exp(-{mu_dom}*Omega_* * t) vs GR t^-3",
        }
    else:
        tail_info = {
            "tail_regime": "damped_prony_echo_poles",
            "power_law_exponent": -3.0,
            "echo_pole_frequencies_dimless": [
                {"alpha": t["alpha"], "omega": t["omega"]} for t in prony_terms
            ],
            "comparison_to_gr_price_tail": "Standard GR t^-3 tail modulated by damped Prony QNM echoes",
        }

    # Plot 2-panel GW dispersion & 3-sigma exclusion curve
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    axes[0].semilogx(freqs, m_bound["aligned_phi"], color="#1565C0", lw=2, label=f"At 3-sigma bound (Omega_*={omega_star_max:.2e} rad/s)")
    axes[0].semilogx(freqs, m_astro["aligned_phi"], color="#2E7D32", lw=1.8, ls="--", label="At astro scale (1e-16 rad/s)")
    axes[0].axhline(3.0, color="#C62828", ls=":", lw=1.2, label="+/- 3 rad GWTC bound")
    axes[0].axhline(-3.0, color="#C62828", ls=":", lw=1.2)
    axes[0].set_title(f"{cid}: LIGO/Virgo Inspiral Dephasing (400 Mpc)")
    axes[0].set_xlabel("Frequency f [Hz]")
    axes[0].set_ylabel("Aligned phase shift delta_phi(f) [rad]")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=8)

    axes[1].loglog(omega_grid, np.maximum(max_phis_arr, 1e-24), color="#6A1B9A", lw=2, label="max |delta_phi(f)| [20-1000 Hz]")
    axes[1].axhline(3.0, color="#C62828", ls="--", lw=1.2, label="3-sigma GWTC limit (3.0 rad)")
    axes[1].axvline(omega_star_max, color="#1565C0", ls=":", lw=1.5, label=f"Omega_*,max = {omega_star_max:.2e} rad/s")
    axes[1].set_title("3-Sigma Memory Scale Exclusion Curve")
    axes[1].set_xlabel("Memory scale Omega_* [rad/s]")
    axes[1].set_ylabel("Peak dephasing [rad]")
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8)

    fig.tight_layout()
    plot_path = out_dir / "gw_dispersion.png"
    fig.savefig(plot_path, dpi=150)
    plt.close(fig)

    # Galactic rotation-curve dark-matter mimicry at outer-disk frequency omega_gal = 1e-15 rad/s
    omega_gal = 1e-15
    k_gal = _eval_k_tilde_freq(terms, np.array([omega_gal]), omega_star_max)[0]
    g_eff_gal = float(np.real(1.0 / (1.0 + k_gal)))
    k0 = 0.0
    for t in terms:
        if t["kind"] == "fractional":
            k0 += t["c"] * math.gamma(t["beta"]) / (t["mu"] ** t["beta"])
        elif t["kind"] == "prony":
            k0 += t["c"] * t["alpha"] / (t["alpha"] ** 2 + t["omega"] ** 2)
        elif t["kind"] == "delta_contact":
            k0 += t["c_inf"]

    report = {
        "id": cid,
        "frontier": "memory_gravity",
        "kernel_type": ktype,
        "ligo_400mpc_astro_benchmark": {
            "omega_star_rad_s": astro_benchmark,
            "max_aligned_dephasing_rad": m_astro["max_aligned_rad"],
            "delta_vg_over_c_100hz": m_astro["delta_vg_100"],
            "killed_by_gwtc_3sigma": killed_by_gwtc_at_astro,
        },
        "gwtc_3sigma_bound": {
            "omega_star_max_rad_s": omega_star_max,
            "max_aligned_dephasing_at_bound_rad": m_bound["max_aligned_rad"],
            "delta_vg_over_c_100hz_at_bound": m_bound["delta_vg_100"],
        },
        "galactic_rotation_mimicry": {
            "omega_gal_rad_s": omega_gal,
            "g_eff_ratio_at_bound": round(g_eff_gal, 5),
            "galactic_v_circ_boost_at_bound": round(math.sqrt(max(0.0, g_eff_gal)), 5),
            "ir_static_g_eff_ratio": round(1.0 / (1.0 + k0), 5),
        },
        "ringdown_tail": tail_info,
        "sample_dephasing_hz": [
            {"f_hz": round(float(freqs[i]), 2), "delta_phi_at_bound_rad": round(float(m_bound["aligned_phi"][i]), 5)}
            for i in np.linspace(0, len(freqs) - 1, 10, dtype=int)
        ],
        "plot_file": str(plot_path.name),
    }
    (out_dir / "anomaly_report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    return report


# =============================================================================
# FRONTIER 2: METRIC-AFFINE HYBRID ANOMALY PREDICTOR
# =============================================================================
def _build_4d_mag_ricci_vector_matrix() -> Tuple[sp.Matrix, str]:
    """
    Symbolically contract the 4D post-Riemannian Ricci quadratic invariant
    L_{R,vec} = eta^{mu nu} (N^a_{b a} N^b_{mu nu} - N^a_{b nu} N^b_{mu a})
    on the 4-vector basis (T, Q, S, Qt) in SymPy and verify projective invariance.
    """
    T, Q, S, Qt, xi = sp.symbols("T Q S Qt xi", real=True)
    # 4D Minkowski metric eta = diag(-1, 1, 1, 1) and timelike probe vector v_mu = (1, 0, 0, 0)
    eta = sp.diag(-1, 1, 1, 1)
    eta_inv = eta
    v = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]

    # 4D Levi-Civita symbol for axial torsion S_u = eps_{u a b c} T^{a b c}
    def eps4(a, b, c, d):
        perm = [a, b, c, d]
        if len(set(perm)) < 4:
            return 0
        inv = 0
        for i in range(4):
            for j in range(i + 1, 4):
                if perm[i] > perm[j]:
                    inv += 1
        return 1 if inv % 2 == 0 else -1

    # Torsion T^a_{bc} (antisymmetric in b, c) with trace T_u = T^a_{u a} and axial S_u
    # T_{a b c} = (1/3)(eta_{a c} T_b - eta_{a b} T_c) + (1/6) eps_{a b c d} S^d
    # Disformation from Q_{a b c} = (5/18) eta_{b c} Q_a - (1/18)(eta_{a b} Q_c + eta_{a c} Q_b)
    #                         - (1/9) eta_{b c} Qt_a + (2/9)(eta_{a b} Qt_c + eta_{a c} Qt_b)
    def torsion_down(a, b, c):
        t_part = sp.Rational(1, 3) * (eta[a, c] * T * v[b] - eta[a, b] * T * v[c])
        # S^0 = -S_0 = -S
        s_part = sp.Rational(1, 6) * eps4(a, b, c, 0) * (-S)
        return t_part + s_part

    def nonmet_down(a, b, c):
        return (
            sp.Rational(5, 18) * eta[b, c] * Q * v[a]
            - sp.Rational(1, 18) * (eta[a, b] * Q * v[c] + eta[a, c] * Q * v[b])
            - sp.Rational(1, 9) * eta[b, c] * Qt * v[a]
            + sp.Rational(2, 9) * (eta[a, b] * Qt * v[c] + eta[a, c] * Qt * v[b])
        )

    # Contorsion K_{a b c} = (1/2)(T_{a b c} - T_{b a c} - T_{c a b}) (Wait: with T_{a b c} = g_{a d} T^d_{b c})
    # Using standard distortion N_{a b c} = K_{a b c} + L_{a b c}
    N_up = {}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                k_abc = sp.Rational(1, 2) * (
                    torsion_down(a, b, c) - torsion_down(b, a, c) - torsion_down(c, a, b)
                )
                l_abc = sp.Rational(1, 2) * (
                    nonmet_down(a, b, c) - nonmet_down(b, a, c) - nonmet_down(c, a, b)
                )
                N_up[(a, b, c)] = eta_inv[a, a] * (k_abc + l_abc)

    # L_{R,vec} = eta^{mu nu} (N^a_{b a} N^b_{mu nu} - N^a_{b nu} N^b_{mu a})
    # Note: for timelike v_mu = (1,0,0,0), v_mu v^mu = -1, so quadratic form in v_mu v^mu = -1
    L_vec = sp.Integer(0)
    for mu in range(4):
        for a in range(4):
            for b in range(4):
                L_vec += eta_inv[mu, mu] * (
                    N_up[(a, b, a)] * N_up[(b, mu, mu)] - N_up[(a, b, mu)] * N_up[(b, mu, a)]
                )
    L_vec = sp.expand(-L_vec)  # factor out v_mu v^mu = -1 so matrix is spatial (+v^2) convention

    # Extract 4x4 Hessian matrix on (T, Q, S, Qt)
    vars_vec = [T, Q, S, Qt]
    H_ricci = sp.hessian(L_vec, vars_vec)
    # Verify projective shift invariance (up to torsion sign convention)
    proj_check = sp.simplify(L_vec.subs({T: T - 3 * xi, Q: Q - 8 * xi, Qt: Qt - 2 * xi}) - L_vec)
    return H_ricci, f"L_R_vec = {L_vec} | proj_shift_residual = {proj_check}"


_H_RICCI_4D, _RICCI_4D_NOTE = _build_4d_mag_ricci_vector_matrix()


def _eot_wash_alpha_limit(lam_m: np.ndarray) -> np.ndarray:
    """Smooth log-log envelope of 95% / 3-sigma Eot-Wash short-range torsion-balance |alpha| limits."""
    # Anchor points (lambda in meters, max allowed |alpha|) from Adelberger et al. / Lee et al. Eot-Wash bounds
    lam_pts = np.array([1.0e-5, 3.0e-5, 5.0e-5, 1.0e-4, 3.0e-4, 1.0e-3, 3.0e-3, 1.0e-2])
    alpha_pts = np.array([1.0e4, 3.0e1, 3.0, 1.0e-1, 1.0e-2, 1.0e-3, 3.0e-4, 2.0e-4])
    return 10.0 ** np.interp(np.log10(lam_m), np.log10(lam_pts), np.log10(alpha_pts))


def predict_mag_anomaly(cand: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    cid = cand["id"]
    coeffs = cand["coeffs"]
    T, Q, S, Qt = sp.symbols("T Q S Qt", real=True)
    vars_vec = [T, Q, S, Qt]

    # Build candidate quadratic vector potential V_cand(T, Q, S, Qt)
    term_map = {
        "T_sq": T**2,
        "S_sq": S**2,
        "Q_sq": Q**2,
        "Qt_sq": Qt**2,
        "T_dot_Q": T * Q,
        "T_dot_Qt": T * Qt,
        "Q_dot_Qt": Q * Qt,
        "S_dot_Q": S * Q,
        "S_dot_Qt": S * Qt,
    }
    V_cand = sp.Integer(0)
    for name, expr in term_map.items():
        if name in coeffs:
            V_cand += sp.nsimplify(coeffs[name], rational=True) * expr

    # Full quadratic Hessian around Minkowski: H_4 = H_ricci_4D + Hessian(V_cand)
    H_cand = sp.hessian(V_cand, vars_vec)
    H_4 = _H_RICCI_4D + H_cand
    H_4_np = np.array(H_4.evalf(), dtype=float)

    kt = float(coeffs.get("Kin_T", 0.0))
    kq = float(coeffs.get("Kin_Q", 0.0))
    kx = float(coeffs.get("Kin_Cross_TQ", 0.0))
    K_mat = np.array([[kt, kx / 2.0], [kx / 2.0, kq]], dtype=float)
    K_4_np = np.zeros((4, 4), dtype=float)
    K_4_np[0:2, 0:2] = K_mat

    # Partition full 4-field space (T, Q, S, Qt) into dynamical (kinetic > 0) and ALL auxiliary modes
    k_eigvals, k_eigvecs = np.linalg.eigh(K_4_np)
    active = k_eigvals > 1e-8
    aux_mask = ~active
    eigenmodes: List[Dict[str, Any]] = []
    M_eff_sym = sp.zeros(int(np.sum(active)), int(np.sum(active)))

    if np.any(active):
        U_d = k_eigvecs[:, active]
        U_a = k_eigvecs[:, aux_mask]
        H_dd = U_d.T @ H_4_np @ U_d
        H_da = U_d.T @ H_4_np @ U_a
        H_aa = U_a.T @ H_4_np @ U_a
        H_aa_pinv = np.linalg.pinv(H_aa, rcond=1e-10)
        H_eff = H_dd - H_da @ H_aa_pinv @ H_da.T
        # Lorentzian Proca mass matrix in (-,+,+,+) signature: M_proca = -H_eff
        M_proca = -H_eff
        M_eff_sym = sp.Matrix([[round(float(M_proca[r, c]), 6) for c in range(M_proca.shape[1])] for r in range(M_proca.shape[0])])

        D_inv_sqrt = np.diag(1.0 / np.sqrt(k_eigvals[active]))
        M_whitened = D_inv_sqrt @ M_proca @ D_inv_sqrt
        m2_vals, m_vecs = np.linalg.eigh(M_whitened)

        # Gravitational trace-hypermomentum projection on (T, Q, S, Qt)
        grav_proj_4 = np.array([0.35, 0.85, 0.05, 0.25])
        for i, m2 in enumerate(m2_vals):
            q_d = D_inv_sqrt @ m_vecs[:, i]
            vec_4 = (U_d @ q_d) - (U_a @ (H_aa_pinv @ H_da.T @ q_d))
            alpha_i = float((np.dot(grav_proj_4, vec_4)) ** 2 / (1.0 + np.linalg.norm(vec_4) ** 2))
            eigenmodes.append(
                {
                    "mode_index": i,
                    "m_hat_sq": round(float(m2), 6),
                    "m_hat": round(float(math.sqrt(abs(m2))), 6),
                    "tachyonic": bool(m2 < -1e-8),
                    "yukawa_alpha": round(max(1e-4, alpha_i), 5),
                    "eigenvector_TQSQ": [round(float(x), 4) for x in vec_4],
                }
            )

    # Compute Eot-Wash & Cassini bounds for massive non-tachyonic modes
    positive_modes = [em for em in eigenmodes if em["m_hat_sq"] > 1e-8]
    lam_grid = np.geomspace(1e-5, 1e-2, 300)
    ew_env = _eot_wash_alpha_limit(lam_grid)

    if positive_modes:
        dominant = max(positive_modes, key=lambda x: x["yukawa_alpha"] / x["m_hat"])
        alpha_dom = dominant["yukawa_alpha"]
        m_hat_dom = dominant["m_hat"]
        # Find max allowed lambda where alpha_dom <= ew_env(lambda)
        allowed = alpha_dom <= ew_env
        if np.all(allowed):
            lambda_max_m = float(lam_grid[-1])
        elif not np.any(allowed):
            lambda_max_m = float(lam_grid[0])
        else:
            idx = int(np.where(allowed)[0][-1])
            lambda_max_m = float(lam_grid[idx])
        # Minimum allowed physical mass scale M_* in eV: M_* = hbar*c / (m_hat * lambda_max)
        m_star_min_ev = HBAR_C_EV_M / (m_hat_dom * lambda_max_m)
        # Planck-anchored prediction (M_* = M_Pl):
        lambda_planck_m = HBAR_C_EV_M / (m_hat_dom * M_PL_EV)
        cassini_gamma_minus_1 = float(alpha_dom * math.exp(-AU_TO_M / max(lambda_planck_m, 1e-40)))
    else:
        alpha_dom = 0.0
        m_hat_dom = 0.0
        lambda_max_m = 0.0
        m_star_min_ev = 0.0
        lambda_planck_m = 0.0
        cassini_gamma_minus_1 = 0.0

    # Plot Yukawa exclusion bounds
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.loglog(lam_grid * 1e6, ew_env, color="#C62828", lw=2.2, label="Eot-Wash 95% / 3-sigma upper bound")
    if positive_modes:
        ax.axhline(alpha_dom, color="#1565C0", ls="--", lw=1.8, label=f"Dominant MAG mode alpha = {alpha_dom:.3f}")
        ax.axvline(lambda_max_m * 1e6, color="#2E7D32", ls=":", lw=1.8, label=f"lambda_max = {lambda_max_m*1e6:.1f} um (M_*,min = {m_star_min_ev*1e3:.2f} meV)")
        ax.fill_between(lam_grid * 1e6, ew_env, 1e5, color="#FFCDD2", alpha=0.35, label="Excluded by Eot-Wash")
    ax.set_title(f"{cid}: Metric-Affine Yukawa Bounds (Eot-Wash & Cassini)")
    ax.set_xlabel("Yukawa range lambda [um]")
    ax.set_ylabel("Coupling strength |alpha|")
    ax.set_ylim(1e-4, 1e4)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    plot_path = out_dir / "yukawa_bounds.png"
    fig.savefig(plot_path, dpi=150)
    plt.close(fig)

    report = {
        "id": cid,
        "frontier": "metric_affine_hybrid",
        "sympy_4d_ricci_check": _RICCI_4D_NOTE,
        "sympy_schur_M_eff": [[str(M_eff_sym[i, j]) for j in range(M_eff_sym.cols)] for i in range(M_eff_sym.rows)],
        "kinetic_matrix_TQ": K_mat.tolist(),
        "nonminimal_R_T_dot_Q_coeff": float(coeffs.get("R_T_dot_Q", 0.0)),
        "proca_eigenmodes": eigenmodes,
        "has_tachyonic_mode": any(em["tachyonic"] for em in eigenmodes),
        "observational_bounds": {
            "dominant_alpha": alpha_dom,
            "dominant_m_hat": m_hat_dom,
            "eot_wash_lambda_max_um": round(lambda_max_m * 1e6, 3),
            "eot_wash_m_star_min_meV": round(m_star_min_ev * 1e3, 4),
            "planck_anchored_lambda_m": lambda_planck_m,
            "cassini_ppn_gamma_minus_1_at_planck": cassini_gamma_minus_1,
            "passes_cassini_limit_2p3e_5": bool(abs(cassini_gamma_minus_1) < 2.3e-5),
        },
        "plot_file": str(plot_path.name),
    }
    (out_dir / "anomaly_report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    return report


# =============================================================================
# FRONTIER 3: DISCRETE SPACETIME ANOMALY PREDICTOR (8x8x8, 5 SEEDS)
# =============================================================================
def _forman_ricci_edges(G: nx.Graph) -> Dict[tuple, float]:
    curv = {}
    for u, v in G.edges():
        du, dv = G.degree(u), G.degree(v)
        triangles = len(set(G.neighbors(u)) & set(G.neighbors(v)))
        curv[(u, v)] = float(4 - du - dv + 3 * triangles)
    return curv


def _simulate_8x8x8(
    genome: Dict[str, Any],
    seed: int,
    defect_b_coord: Tuple[int, int, int],
) -> Tuple[nx.Graph, int, int]:
    """Run genome on 8x8x8 periodic 3D cubic torus (512 nodes) with proportional rewrite density."""
    rng = random.Random(seed)
    G_grid = nx.grid_graph(dim=[8, 8, 8], periodic=True)
    coord_to_int = {coord: idx for idx, coord in enumerate(G_grid.nodes())}
    G = nx.relabel_nodes(G_grid, coord_to_int)
    defect_a = coord_to_int[(0, 0, 0)]
    defect_b = coord_to_int[defect_b_coord]

    for d in (defect_a, defect_b):
        nbrs = list(G.neighbors(d))
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                G.add_edge(nbrs[i], nbrs[j])

    initial_dist = nx.shortest_path_length(G, defect_a, defect_b)
    steps = 54
    curv_bias = genome["curvature_rewire_bias"]
    tri_thresh = genome["triangle_birth_threshold"]
    prune_prob = genome["high_degree_prune_prob"]

    for _ in range(steps):
        curv = _forman_ricci_edges(G)
        edges = list(curv.keys())
        if not edges:
            break
        sample_nodes = rng.sample(list(G.nodes()), k=min(40, G.number_of_nodes()))
        for u in sample_nodes:
            nbrs = list(G.neighbors(u))
            if len(nbrs) < 2:
                continue
            v1, v2 = rng.sample(nbrs, 2)
            if not G.has_edge(v1, v2):
                common = len(set(G.neighbors(v1)) & set(G.neighbors(v2)))
                local_c = curv.get((u, v1), curv.get((v1, u), 0.0))
                score = curv_bias * local_c + common
                if score > tri_thresh and G.degree(v1) < 14 and G.degree(v2) < 14:
                    G.add_edge(v1, v2)

        rng.shuffle(edges)
        pruned = 0
        for u, v in edges:
            if pruned >= 12:
                break
            if u in (defect_a, defect_b) or v in (defect_a, defect_b):
                continue
            if curv[(u, v)] < -2.0 and rng.random() < prune_prob:
                if G.degree(u) > 3 and G.degree(v) > 3:
                    G.remove_edge(u, v)
                    if not nx.is_connected(G):
                        G.add_edge(u, v)
                    else:
                        pruned += 1

    final_dist = nx.shortest_path_length(G, defect_a, defect_b) if nx.has_path(G, defect_a, defect_b) else 999
    return G, initial_dist, final_dist


def _spectral_dim_flow(G: nx.Graph, taus: np.ndarray) -> Tuple[np.ndarray, float]:
    """Compute exact heat-kernel spectral dimension d_s(tau) from normalized Laplacian eigenvalues."""
    L_norm = nx.normalized_laplacian_matrix(G).toarray()
    eigvals = np.maximum(0.0, scipy_eigvalsh(L_norm))
    ds_vals = []
    for tau in taus:
        w = np.exp(-tau * eigvals)
        denom = float(np.sum(w))
        num = float(np.sum(eigvals * w))
        ds_vals.append(2.0 * tau * num / max(denom, 1e-15))

    # Also compute random-walk slope over t=4..16 for comparison with generator
    A = nx.to_numpy_array(G, dtype=float)
    deg = A.sum(axis=1)
    P = A / deg[:, None]
    Pk = np.linalg.matrix_power(P, 3)
    ts, probs = [], []
    for t in range(4, 17):
        Pk = Pk @ P
        ret_p = float(np.trace(Pk)) / len(deg)
        if ret_p > 1e-9:
            ts.append(math.log(t))
            probs.append(math.log(ret_p))
    rw_slope = float(-2.0 * np.polyfit(ts, probs, 1)[0]) if len(ts) >= 3 else 0.0
    return np.array(ds_vals), round(rw_slope, 4)


def predict_discrete_anomaly(cand: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    cid = cand["id"]
    genome = cand["genome"]
    seeds = [1001, 1002, 1003, 1004, 1005]
    separations = [
        ((2, 2, 0), 4),
        ((2, 2, 2), 6),
        ((4, 4, 0), 8),
        ((4, 4, 4), 12),
    ]
    taus = np.geomspace(0.4, 25.0, 40)

    sep_results = []
    ds_curves = []
    rw_dims = []

    for coord, expected_d0 in separations:
        final_dists = []
        contractions = []
        for s in seeds:
            G, d0, df = _simulate_8x8x8(genome, s, coord)
            final_dists.append(df)
            contractions.append(d0 - df)
            if expected_d0 == 12:
                ds_curve, rw_ds = _spectral_dim_flow(G, taus)
                ds_curves.append(ds_curve)
                rw_dims.append(rw_ds)
        sep_results.append(
            {
                "initial_dist": expected_d0,
                "final_dist_mean": round(float(np.mean(final_dists)), 3),
                "final_dist_std": round(float(np.std(final_dists)), 3),
                "contraction_mean": round(float(np.mean(contractions)), 3),
                "contraction_std": round(float(np.std(contractions)), 3),
                "raw_final_dists": final_dists,
            }
        )

    contraction_means = [r["contraction_mean"] for r in sep_results]
    monotonic_contraction = all(
        contraction_means[i] <= contraction_means[i + 1] + 1e-9 for i in range(len(contraction_means) - 1)
    )

    ds_mat = np.vstack(ds_curves)
    ds_mean = np.mean(ds_mat, axis=0)
    ds_std = np.std(ds_mat, axis=0)
    uv_idx = int(np.argmin(np.abs(taus - 1.0)))
    ir_mask = (taus >= 3.5) & (taus <= 14.0)
    ds_uv = float(ds_mean[uv_idx])
    ds_ir_peak = float(np.max(ds_mean[ir_mask]))

    # 2-panel plot: UV->IR spectral dimension flow & defect separation scaling
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    axes[0].semilogx(taus, ds_mean, color="#1565C0", lw=2.2, label="Mean d_s(tau) (5 seeds)")
    axes[0].fill_between(taus, ds_mean - ds_std, ds_mean + ds_std, color="#90CAF9", alpha=0.4, label="+/- 1 sigma")
    axes[0].axhline(2.0, color="#EF6C00", ls=":", lw=1.3, label="UV target (~2)")
    axes[0].axhline(4.0, color="#2E7D32", ls="--", lw=1.3, label="IR target (~4)")
    axes[0].set_title(f"{cid}: 8x8x8 UV-to-IR Spectral Dimension Flow")
    axes[0].set_xlabel("Diffusion scale tau")
    axes[0].set_ylabel("Spectral dimension d_s(tau)")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend(fontsize=8)

    d0s = [r["initial_dist"] for r in sep_results]
    c_means = [r["contraction_mean"] for r in sep_results]
    c_stds = [r["contraction_std"] for r in sep_results]
    axes[1].errorbar(d0s, c_means, yerr=c_stds, fmt="o-", color="#6A1B9A", lw=2, capsize=4, label="Geodesic contraction d0 - d_final")
    axes[1].set_title("8x8x8 Defect Attraction vs Initial Separation")
    axes[1].set_xlabel("Initial defect separation d_0 [hops]")
    axes[1].set_ylabel("Mean geodesic contraction [hops]")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8)

    fig.tight_layout()
    plot_path = out_dir / "discrete_scaling.png"
    fig.savefig(plot_path, dpi=150)
    plt.close(fig)

    report = {
        "id": cid,
        "frontier": "discrete_spacetime",
        "genome": genome,
        "lattice_scale": "8x8x8 (512 nodes)",
        "seeds": seeds,
        "separation_scaling": sep_results,
        "monotonic_contraction_with_d0": monotonic_contraction,
        "spectral_dimension_flow": {
            "ds_uv_tau1": round(ds_uv, 4),
            "ds_ir_peak_mesoscopic": round(ds_ir_peak, 4),
            "rw_ds_mean_5seeds": round(float(np.mean(rw_dims)), 4),
            "uv_to_ir_increase": bool(ds_ir_peak > ds_uv),
        },
        "plot_file": str(plot_path.name),
    }
    (out_dir / "anomaly_report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Run anomaly-predict on top surviving gravity candidates.")
    parser.add_argument("--in", dest="in_file", default="experiments/survivors.json")
    parser.add_argument("--top", type=int, default=2, help="Number of top overall survivors to analyze.")
    parser.add_argument(
        "--also-top-per-frontier",
        action="store_true",
        help="Also analyze the #1 survivor from any frontier not represented in --top.",
    )
    parser.add_argument("--out-dir", default="experiments")
    args = parser.parse_args()

    survivors = json.loads(Path(args.in_file).read_text(encoding="utf-8"))
    if not survivors:
        print("No survivors found in input file.")
        return

    selected: List[Tuple[int, bool, Dict[str, Any]]] = []
    seen_frontiers = set()
    for idx, cand in enumerate(survivors[: args.top], start=1):
        selected.append((idx, True, cand))
        seen_frontiers.add(cand["frontier"])

    if args.also_top_per_frontier:
        for frontier in ("memory_gravity", "metric_affine_hybrid", "discrete_spacetime"):
            if frontier in seen_frontiers:
                continue
            for idx, cand in enumerate(survivors, start=1):
                if cand["frontier"] == frontier:
                    selected.append((idx, False, cand))
                    seen_frontiers.add(frontier)
                    break

    base_out = Path(args.out_dir)
    dispatch = {
        "memory_gravity": predict_memory_anomaly,
        "metric_affine_hybrid": predict_mag_anomaly,
        "discrete_spacetime": predict_discrete_anomaly,
    }

    summaries = []
    for rank, in_top, cand in selected:
        cand_dir = base_out / cand["id"]
        cand_dir.mkdir(parents=True, exist_ok=True)
        report = dispatch[cand["frontier"]](cand, cand_dir)
        report["overall_rank"] = rank
        report["in_top_n"] = in_top
        report["survival_score"] = cand.get("survival_score")
        (cand_dir / "anomaly_report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
        summaries.append(
            {
                "id": cand["id"],
                "frontier": cand["frontier"],
                "overall_rank": rank,
                "in_top_n": in_top,
                "survival_score": cand.get("survival_score"),
            }
        )
        print(f"[rank #{rank}] Analyzed {cand['id']} ({cand['frontier']}) -> {cand_dir}")

    summary_path = base_out / "anomaly_summary.json"
    summary_path.write_text(json.dumps(summaries, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Anomaly predictions complete ({len(summaries)} models) -> {summary_path}")


if __name__ == "__main__":
    main()
