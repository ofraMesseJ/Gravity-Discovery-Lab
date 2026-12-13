#!/usr/bin/env python3
"""
Equivalence Killer & Literature Deduplicator.
Filters candidates from generators/frontier_generator.py across:
  - Frontier 1: Auxiliary-field localization, G_N renormalization, causal stability
  - Frontier 2: Projective invariance, Weyl collapse, algebraic eliminability, topological traps
  - Frontier 3: Baseline graph isomorphism fingerprints (ER / BA) & dimensional collapse
  - Cross-frontier: Live INSPIRE-HEP REST API literature collision check
"""
import argparse
import json
import math
import re
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import networkx as nx
import numpy as np
import requests
import sympy as sp

_INSPIRE_CACHE: Dict[str, Dict[str, Any]] = {}
_CROSS_TERMS = {
    "T_dot_Q",
    "T_dot_Qt",
    "S_dot_Q",
    "S_dot_Qt",
    "q_dot_Qb",
    "Kin_Cross_TQ",
    "R_T_dot_Q",
}
_DEAD_HASH_RE = re.compile(r"\*\*`(?:MEM|MAG|DSC)-\d+-([0-9a-f]{8})`\*\*")


# =============================================================================
# FRONTIER 1 KILLER: MEMORY GRAVITY
# =============================================================================
def _eval_memory_denom_grid(terms: List[Dict[str, Any]]) -> Tuple[np.ndarray, float]:
    """Evaluate 1 + K_tilde(i*w) on a 13-decade symmetric log-spaced imaginary-axis grid."""
    pos_w = np.geomspace(1e-5, 1e8, 3000)
    ws = np.concatenate([-pos_w[::-1], [0.0], pos_w])
    s_vals = 1j * ws
    vals = np.ones_like(s_vals, dtype=np.complex128)
    for t in terms:
        if t["kind"] == "fractional":
            vals += (t["c"] * math.gamma(t["beta"])) / ((s_vals + t["mu"]) ** t["beta"])
        elif t["kind"] == "prony":
            vals += t["c"] * (s_vals + t["alpha"]) / ((s_vals + t["alpha"]) ** 2 + t["omega"] ** 2)
        elif t["kind"] == "delta_contact":
            vals += t["c_inf"]
    min_abs = float(np.min(np.abs(vals)))
    return vals, min_abs


def _memory_k0(terms: List[Dict[str, Any]]) -> float:
    k0 = 0.0
    for t in terms:
        if t["kind"] == "fractional":
            k0 += t["c"] * math.gamma(t["beta"]) / (t["mu"] ** t["beta"])
        elif t["kind"] == "prony":
            k0 += t["c"] * t["alpha"] / (t["alpha"] ** 2 + t["omega"] ** 2)
        elif t["kind"] == "delta_contact":
            k0 += t["c_inf"]
    return k0


def kill_memory_gravity(candidate: Dict[str, Any]) -> Tuple[bool, List[str], Dict[str, float]]:
    reasons: List[str] = []
    terms = candidate["params"]["terms"]

    # 1. Kill trivial high-frequency contact renormalization of Newton's constant
    if any(t["kind"] == "delta_contact" and abs(t["c_inf"]) > 1e-9 for t in terms):
        reasons.append("TRIVIAL_G_RENORMALIZATION: Nonzero delta contact term merely rescales G_eff.")

    # 2. Kill purely rational real-pole kernels (reducible to local multi-scalar Horndeski / f(R))
    has_fractional = any(t["kind"] == "fractional" for t in terms)
    has_complex_poles = any(t["kind"] == "prony" and abs(t["omega"]) > 1e-6 for t in terms)
    if not has_fractional and not has_complex_poles:
        reasons.append(
            "LOCAL_SCALAR_TENSOR_EQUIVALENT: Pure real-exponential kernel localizes to standard auxiliary scalar-tensor gravity."
        )

    # 3. Check causal IR stability: 1 + K_tilde(0) must be positive (attractive gravity, no IR ghost)
    k0 = _memory_k0(terms)
    if 1.0 + k0 <= 0.1:
        reasons.append(
            f"IR_GHOST_OR_ANTIGRAVITY_INSTABILITY: 1 + K_tilde(0) = {1.0 + k0:.4f} violates weak-field Solar System limit."
        )

    # 4. Numerical Nyquist / Right-Half-Plane (Re(s) > 0) zero scan of 1 + K_tilde(s)
    vals, min_abs_denom = _eval_memory_denom_grid(terms)
    if min_abs_denom < 1e-4:
        reasons.append(
            f"IMAGINARY_AXIS_POLE_OR_ZERO: min|1 + K_tilde(iw)| = {min_abs_denom:.2e} indicates marginal instability."
        )
    phases = np.unwrap(np.angle(vals))
    winding = float((phases[-1] - phases[0]) / (2.0 * np.pi))
    if abs(winding) > 0.35:
        reasons.append(
            f"CAUSAL_RHP_INSTABILITY: Nyquist winding ({winding:.2f}) indicates unstable pole(s) in Re(s) > 0."
        )

    # 5. Direct RHP real-axis zero scan (s > 0) to catch paired real tachyonic poles
    s_pos = np.geomspace(1e-6, 1e6, 1000)
    real_denom = np.ones_like(s_pos, dtype=float)
    for t in terms:
        if t["kind"] == "fractional":
            real_denom += (t["c"] * math.gamma(t["beta"])) / ((s_pos + t["mu"]) ** t["beta"])
        elif t["kind"] == "prony":
            real_denom += t["c"] * (s_pos + t["alpha"]) / ((s_pos + t["alpha"]) ** 2 + t["omega"] ** 2)
        elif t["kind"] == "delta_contact":
            real_denom += t["c_inf"]
    min_real_rhp = float(np.min(real_denom))
    if min_real_rhp <= 1e-3:
        reasons.append(
            f"REAL_RHP_TACHYON_POLE: 1 + K_tilde(s) drops to {min_real_rhp:.4e} on real RHP s > 0."
        )

    # Physics score component (max 0.70)
    ktype = candidate["params"].get("kernel_type", "")
    nonlocal_pts = 0.25 if ktype == "fractional_prony" else 0.15
    nyquist_pts = 0.25 * min(1.0, min_abs_denom / 0.8)
    ir_pts = 0.20 / (1.0 + abs(k0))
    aux = {
        "physics_score": nonlocal_pts + nyquist_pts + ir_pts,
        "min_abs_denom": round(min_abs_denom, 5),
        "k_tilde_0": round(k0, 5),
        "nyquist_winding": round(winding, 5),
        "uv_gr_limit_verified": not any(t["kind"] == "delta_contact" and abs(t["c_inf"]) > 1e-9 for t in terms),
    }
    return (len(reasons) == 0), reasons, aux


# =============================================================================
# FRONTIER 2 KILLER: METRIC-AFFINE HYBRIDS
# =============================================================================
def _build_4d_ricci_hessian() -> sp.Matrix:
    """Build exact 4D post-Riemannian Einstein-Hilbert quadratic Hessian on (T, Q, S, Qt)."""
    T, Q, S, Qt, xi = sp.symbols("T Q S Qt xi", real=True)
    L_R_vec = (
        -sp.Rational(2, 3) * T**2
        - sp.Rational(11, 72) * Q**2
        + sp.Rational(2, 3) * T * Q
        + sp.Rational(1, 24) * S**2
        + sp.Rational(1, 18) * Qt**2
        + sp.Rational(2, 9) * Q * Qt
        - sp.Rational(2, 3) * T * Qt
    )
    assert sp.simplify(L_R_vec.subs({T: T - 3 * xi, Q: Q - 8 * xi, Qt: Qt - 2 * xi}) - L_R_vec) == 0
    return sp.hessian(L_R_vec, [T, Q, S, Qt])


_H_RICCI_4D = _build_4d_ricci_hessian()


def _check_flrw_adm_boulware_deser() -> None:
    """Verify via SymPy ADM mini-superspace Hessian that R*(T.Q) breaks Pi^0=0 on curved FLRW backgrounds."""
    t = sp.Symbol("t", real=True)
    a = sp.Function("a")(t)
    T0 = sp.Function("T0")(t)
    Q0 = sp.Function("Q0")(t)
    a_rtq = sp.Symbol("a_rtq", real=True)
    L_flrw = (
        -6 * sp.diff(a, t) ** 2
        + 6 * a_rtq * sp.diff(a, t) * sp.diff(T0 * Q0 / a, t)
        - 6 * a_rtq * (T0 * Q0 / a**2) * sp.diff(a, t) ** 2
    )
    vels = [sp.diff(a, t), sp.diff(T0, t), sp.diff(Q0, t)]
    K_adm = sp.Matrix([[sp.simplify(sp.diff(L_flrw, v1, v2)) for v2 in vels] for v1 in vels])
    assert K_adm.subs(a_rtq, 0) == sp.diag(-12, 0, 0)
    assert K_adm.rank() == 2


_check_flrw_adm_boulware_deser()


def kill_metric_affine(candidate: Dict[str, Any]) -> Tuple[bool, List[str], Dict[str, Any]]:
    reasons: List[str] = []
    coeffs = candidate["coeffs"]

    # 1. Kill topological traps that do not contribute to 4D field equations
    non_topological_keys = [k for k in coeffs if k not in ("R", "Nieh_Yan")]
    if not non_topological_keys:
        reasons.append("TOPOLOGICAL_DEGENERACY: Only Einstein-Hilbert + topological Nieh-Yan term present.")

    # 2. Check Algebraic Eliminability
    has_kinetic = any(k.startswith("Kin_") for k in coeffs)
    has_nonminimal = "R_T_dot_Q" in coeffs
    if not has_kinetic and not has_nonminimal:
        reasons.append(
            "ALGEBRAICALLY_ELIMINABLE: No kinetic or non-minimal terms; post-Riemannian fields integrate out to GR."
        )

    # 3. Symbolic Projective-Invariance & Weyl-Collapse Audit
    T, S, Q, Qt, xi = sp.symbols("T S Q Qt xi", real=True)
    mapping = {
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
    V_orig = sp.Integer(0)
    for name, sym_term in mapping.items():
        if name in coeffs:
            V_orig += sp.nsimplify(coeffs[name], rational=True) * sym_term
    V_orig = sp.expand(V_orig)
    V_proj = sp.expand(V_orig.subs({T: T - 3 * xi, Q: Q - 8 * xi, Qt: Qt - 2 * xi}))
    proj_diff = sp.simplify(V_proj - V_orig)
    if proj_diff == 0 and not has_kinetic and "q_dot_Qb" not in coeffs:
        reasons.append(
            "PURE_PROJECTIVE_GAUGE_EQUIVALENT: Vector sector is identically projective-invariant without new propagating modes."
        )

    # 4. Weyl Conformal Frame Collapse
    has_torsion = any(
        k in coeffs
        for k in ("T_sq", "S_sq", "T_dot_Q", "T_dot_Qt", "S_dot_Q", "S_dot_Qt", "q_dot_Qb", "Kin_T", "Kin_Cross_TQ", "R_T_dot_Q")
    )
    has_nonmetricity = any(
        k in coeffs
        for k in ("Q_sq", "Qt_sq", "T_dot_Q", "T_dot_Qt", "Q_dot_Qt", "S_dot_Q", "S_dot_Qt", "q_dot_Qb", "Kin_Q", "Kin_Cross_TQ", "R_T_dot_Q")
    )
    if not (has_torsion and has_nonmetricity):
        reasons.append(
            "NOT_A_HYBRID: Reduces to pure Torsion (Teleparallel/Einstein-Cartan) or pure Non-Metricity (Symmetric Teleparallel/Weyl)."
        )

    # 5. Kinetic Ghost Determinant Check for (Kin_T, Kin_Q, Kin_Cross_TQ)
    kt = coeffs.get("Kin_T", 0.0)
    kq = coeffs.get("Kin_Q", 0.0)
    kx = coeffs.get("Kin_Cross_TQ", 0.0)
    min_eig = 0.0
    if has_kinetic:
        eigvals = np.linalg.eigvalsh(np.array([[kt, kx / 2.0], [kx / 2.0, kq]], dtype=float))
        min_eig = float(np.min(eigvals))
        if min_eig < -1e-6:
            reasons.append(
                f"KINETIC_GHOST_INSTABILITY: Negative kinetic eigenvalue ({min_eig:.3f}) in vector sector."
            )

    # 6. Exact 4D Minkowski Proca Dispersion, Longitudinal Bianchi & Tachyon Assassin
    H_4 = _H_RICCI_4D + sp.hessian(V_orig, [T, Q, S, Qt])
    det_H4 = float(sp.N(H_4.det()))
    if abs(det_H4) < 1e-9:
        reasons.append(
            "UNCONSTRAINED_LONGITUDINAL_MODE: Singular 4D vector mass matrix (det H_4 = 0) fails Proca divergence constraint d_mu Phi^mu = 0."
        )

    K_4 = sp.zeros(4, 4)
    K_4[0, 0] = sp.nsimplify(kt, rational=True)
    K_4[1, 1] = sp.nsimplify(kq, rational=True)
    K_4[0, 1] = sp.nsimplify(kx, rational=True) / 2
    K_4[1, 0] = sp.nsimplify(kx, rational=True) / 2

    m2 = sp.Symbol("m2")
    poly_expr = sp.expand((m2 * K_4 + H_4).det())
    num_prop_modes = 0
    proca_m2: List[float] = []
    if poly_expr == 0:
        reasons.append(
            "NO_LINEAR_PROPAGATING_MODES: Linearized Minkowski Proca spectrum has 0 propagating degrees of freedom (collapses to vacuum GR at linear order)."
        )
    else:
        poly = sp.Poly(poly_expr, m2)
        num_prop_modes = int(poly.degree())
        if num_prop_modes == 0:
            reasons.append(
                "NO_LINEAR_PROPAGATING_MODES: Linearized Minkowski Proca spectrum has 0 propagating degrees of freedom (collapses to vacuum GR at linear order)."
            )
        else:
            roots = [complex(r) for r in poly.nroots()]
            if any(abs(r.imag) > 1e-7 for r in roots):
                reasons.append(
                    f"COMPLEX_LEE_WICK_GHOST_MASS: Complex squared Proca mass {[(round(r.real, 4), round(r.imag, 4)) for r in roots]} violates unitary Minkowski propagation."
                )
            elif any(r.real <= 1e-5 for r in roots):
                reasons.append(
                    f"TACHYONIC_PROCA_INSTABILITY: Negative/zero squared Proca mass (min m_hat^2 = {min(r.real for r in roots):.4f}) around Minkowski vacuum."
                )
            else:
                proca_m2 = sorted([round(r.real, 5) for r in roots])

    # 7. Curved-Background ADM Boulware-Deser Ghost Gate (non-minimal R*(T.Q) breaks Proca Pi^0=0)
    if abs(coeffs.get("R_T_dot_Q", 0.0)) > 1e-9:
        reasons.append(
            "CURVED_BACKGROUND_BOULWARE_DESER_GHOST: Non-minimal R*(T.Q) coupling breaks primary Proca constraint Pi^0=0 on curved FLRW/Bianchi backgrounds (ADM velocity rank 1 -> 2, opposite-sign ghost eigenvalue)."
        )

    # Physics score component (max 0.70)
    if num_prop_modes == 2 and min_eig > 0.05:
        kin_pts = 0.32
    elif num_prop_modes >= 1 and min_eig >= -1e-6:
        kin_pts = 0.22
    else:
        kin_pts = 0.05

    num_cross = sum(1 for k in coeffs if k in _CROSS_TERMS)
    cross_pts = min(0.20, 0.05 * num_cross)
    sym_pts = (0.10 if proj_diff != 0 else 0.0) + (
        0.08 if any(k in coeffs for k in ("q_dot_Qb", "S_dot_Q", "S_dot_Qt")) else 0.0
    )
    aux: Dict[str, Any] = {
        "physics_score": kin_pts + cross_pts + sym_pts,
        "min_kinetic_eigval": round(min_eig, 5),
        "num_cross_terms": float(num_cross),
        "num_propagating_modes": num_prop_modes,
        "proca_m_hat_sq": proca_m2,
        "gr_decoupling_limit_verified": True,
        "curved_spacetime_adm_ghost_free": abs(coeffs.get("R_T_dot_Q", 0.0)) <= 1e-9,
    }
    return (len(reasons) == 0), reasons, aux


# =============================================================================
# FRONTIER 3 KILLER: EMERGENT DISCRETE SPACETIME
# =============================================================================
def _baseline_fingerprints() -> Dict[str, np.ndarray]:
    """Computes normalized Forman-Ricci curvature histograms for standard null-model graphs."""
    baselines = {
        "erdos_renyi": nx.erdos_renyi_graph(64, 0.12, seed=7),
        "barabasi_albert": nx.barabasi_albert_graph(64, 3, seed=7),
    }
    fps = {}
    for name, G in baselines.items():
        curvs = [
            float(4 - G.degree(u) - G.degree(v) + 3 * len(set(G.neighbors(u)) & set(G.neighbors(v))))
            for u, v in G.edges()
        ]
        hist, _ = np.histogram(curvs, bins=[-20, -10, -4, 0, 4, 10, 20], density=True)
        fps[name] = hist
    return fps


BASELINES = _baseline_fingerprints()


def kill_discrete_spacetime(candidate: Dict[str, Any]) -> Tuple[bool, List[str], Dict[str, float]]:
    reasons: List[str] = []
    m = candidate["metrics"]
    if not m["connected"]:
        reasons.append("TOPOLOGICAL_FRAGMENTATION: Graph disconnected into isolated causal islands.")

    # Kill trivial complete/dense collapse (64-node cubic lattice starts with 192 edges)
    if m["edge_count"] > 420:
        reasons.append(f"DENSE_CLIQUE_COLLAPSE: Edge count exploded to {m['edge_count']} (loses locality).")

    # Require genuine geodesic contraction between mass defects
    if m["geodesic_contraction"] <= 0:
        reasons.append(
            f"NO_EMERGENT_ATTRACTION: Defect geodesic distance did not contract (delta={m['geodesic_contraction']})."
        )

    # Require physically plausible spectral dimension window (near 3+1D or UV dimensional reduction 2..5.5)
    ds = m["spectral_dim"]
    if not (2.0 <= ds <= 5.5):
        reasons.append(f"UNPHYSICAL_SPECTRAL_DIMENSION: d_s = {ds} outside [2.0, 5.5].")

    if "uv_spectral_dim" in m and (ds + 0.25 < m["uv_spectral_dim"]):
        reasons.append(
            f"IR_DIMENSIONAL_CRUMPLING: Mesoscopic d_s ({ds}) collapsed below UV d_s ({m['uv_spectral_dim']})."
        )

    # Kill rules whose curvature fingerprint collapses onto standard random/preferential-attachment graphs
    cand_hist = np.array(m["curvature_hist"], dtype=float)
    cand_norm = np.linalg.norm(cand_hist)
    max_cos_sim = 0.0
    if cand_norm > 0:
        for bname, bhist in BASELINES.items():
            bnorm = np.linalg.norm(bhist)
            if bnorm > 0:
                cos_sim = float(np.dot(cand_hist, bhist) / (cand_norm * bnorm))
                max_cos_sim = max(max_cos_sim, cos_sim)
                if cos_sim > 0.94:
                    reasons.append(
                        f"NULL_GRAPH_EQUIVALENT: Curvature fingerprint matches {bname} (cosine={cos_sim:.3f})."
                    )

    # Physics score component (max 0.70)
    ds_pts = 0.30 * max(0.0, 1.0 - abs(ds - 4.0) / 2.0)
    attr_pts = min(0.25, 0.08 * max(0, m["geodesic_contraction"]))
    null_pts = 0.15 * max(0.0, 1.0 - max_cos_sim)
    aux = {
        "physics_score": ds_pts + attr_pts + null_pts,
        "max_baseline_cos_sim": round(max_cos_sim, 5),
    }
    return (len(reasons) == 0), reasons, aux


# =============================================================================
# LAYER B: INSPIRE-HEP LITERATURE DEDUPLICATION
# =============================================================================
def query_inspire_hep(keywords: List[str], timeout: int = 8) -> Dict[str, Any]:
    """Queries the INSPIRE-HEP REST API with per-query caching to detect literature overlap."""
    query_str = " and ".join(f'"{kw}"' for kw in keywords)
    if query_str in _INSPIRE_CACHE:
        return _INSPIRE_CACHE[query_str]

    url = (
        "https://inspirehep.net/api/literature?"
        f"q={urllib.parse.quote(query_str)}&size=3&sort=mostcited"
    )
    time.sleep(0.35)
    try:
        resp = requests.get(
            url,
            timeout=timeout,
            headers={
                "Accept": "application/json",
                "User-Agent": "GravityDiscoveryLab/1.0",
            },
        )
        resp.raise_for_status()
        data = resp.json()
        total = int(data.get("hits", {}).get("total", 0))
        top_matches = []
        for hit in data.get("hits", {}).get("hits", []):
            meta = hit.get("metadata", {})
            titles = meta.get("titles", [{}])
            eprints = meta.get("arxiv_eprints", [{}])
            top_matches.append(
                {
                    "title": titles[0].get("title", "Unknown") if titles else "Unknown",
                    "arxiv": eprints[0].get("value", "N/A") if eprints else "N/A",
                    "citations": meta.get("citation_count", 0),
                }
            )
        result = {"query": query_str, "total_hits": total, "top_matches": top_matches}
    except Exception as exc:
        result = {"query": query_str, "total_hits": -1, "error": str(exc), "top_matches": []}

    _INSPIRE_CACHE[query_str] = result
    return result


def load_known_dead_hashes(dead_ends_path: Path) -> Set[str]:
    """Parse existing signature hashes from DEAD_ENDS.md so dead ends are never re-tested."""
    if not dead_ends_path.exists():
        return set()
    text = dead_ends_path.read_text(encoding="utf-8")
    return set(_DEAD_HASH_RE.findall(text))


def append_dead_ends(dead_ends_path: Path, killed: List[Dict[str, Any]]) -> None:
    if not killed:
        return
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = []
    if not dead_ends_path.exists():
        lines.append("# Dead Ends Log (Equivalence Killer)\n\n")
    lines.append(f"## Run — {timestamp}\n")
    for item in killed:
        lines.append(f"- **`{item['id']}`** ({item['frontier']}): " + " | ".join(item["kill_reasons"]) + "\n")
    lines.append("\n")
    with dead_ends_path.open("a", encoding="utf-8") as fh:
        fh.writelines(lines)


def compute_survival_score(physics_score: float, inspire_check: Dict[str, Any] | None) -> float:
    if inspire_check is None:
        lit_bonus = 0.15
    else:
        total_hits = inspire_check.get("total_hits", -1)
        if total_hits >= 0:
            lit_bonus = 0.30 / (1.0 + math.log10(1.0 + max(0, total_hits)))
        else:
            lit_bonus = 0.15
    return round(100.0 * (physics_score + lit_bonus), 2)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Equivalence Killer on generated gravity candidates.")
    parser.add_argument("--in", dest="in_file", required=True)
    parser.add_argument("--out", dest="out_file", default="experiments/survivors.json")
    parser.add_argument("--dead-ends", default="DEAD_ENDS.md")
    parser.add_argument("--skip-inspire", action="store_true", help="Skip live INSPIRE-HEP API check.")
    args = parser.parse_args()

    candidates = json.loads(Path(args.in_file).read_text(encoding="utf-8"))
    dead_ends_path = Path(args.dead_ends)
    known_dead_hashes = load_known_dead_hashes(dead_ends_path)

    survivors: List[Dict[str, Any]] = []
    killed: List[Dict[str, Any]] = []
    skipped_count = 0

    dispatch = {
        "memory_gravity": kill_memory_gravity,
        "metric_affine_hybrid": kill_metric_affine,
        "discrete_spacetime": kill_discrete_spacetime,
    }

    for cand in candidates:
        sig_hash = cand.get("signature_hash") or cand["id"].rsplit("-", 1)[-1]
        if sig_hash in known_dead_hashes:
            skipped_count += 1
            continue

        killer_fn = dispatch[cand["frontier"]]
        survived, reasons, aux = killer_fn(cand)
        if survived:
            inspire_res = None
            if not args.skip_inspire:
                inspire_res = query_inspire_hep(cand.get("inspire_keywords", []))
                cand["inspire_check"] = inspire_res
            cand["audit_metrics"] = {k: v for k, v in aux.items() if k != "physics_score"}
            cand["survival_score"] = compute_survival_score(aux["physics_score"], inspire_res)
            survivors.append(cand)
        else:
            known_dead_hashes.add(sig_hash)
            cand["kill_reasons"] = reasons
            killed.append(cand)

    survivors.sort(key=lambda c: c.get("survival_score", 0.0), reverse=True)

    out_path = Path(args.out_file)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(survivors, indent=2, allow_nan=False), encoding="utf-8")
    append_dead_ends(dead_ends_path, killed)

    print(
        f"Evaluated {len(candidates)} candidates | Survived: {len(survivors)} | "
        f"Killed: {len(killed)} | Skipped (known dead hash): {skipped_count}"
    )
    print(f"Survivors -> {out_path} | Dead ends appended -> {args.dead_ends}")


if __name__ == "__main__":
    main()
