#!/usr/bin/env python3
"""
Multi-Frontier Gravitational Physics Mathematical Generator.
Generates reproducible, hashed candidate models across:
  1. History-Dependent ("Memory") Gravity (causal nonlocal kernels)
  2. Unmapped Metric-Affine Hybrids (R + Torsion + Non-Metricity cross-couplings)
  3. Emergent Discrete Spacetime Rules (local curvature-driven graph dynamics)
"""
import argparse
import hashlib
import json
import math
import random
import warnings
from pathlib import Path
from typing import Any, Dict, List, Tuple

import networkx as nx
import numpy as np
import sympy as sp
from scipy.linalg import eigvalsh as scipy_eigvalsh


def stable_hash(payload: Dict[str, Any]) -> str:
    """Return a deterministic 16-char SHA-256 hex digest for a candidate payload."""
    encoded = json.dumps(payload, sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()[:16]


# =============================================================================
# FRONTIER 1: HISTORY-DEPENDENT ("MEMORY") GRAVITY
# =============================================================================
class MemoryGravityGenerator:
    """
    Generates causal retarded memory kernels K(tau) for modified field equations:
        G_uv(t) + integral_0^t K(t - t') G_uv(t') dt' = 8*pi*G * T_uv(t)
    Combines:
      - Fractional power-law tail: c_f * tau^(beta - 1) * exp(-mu * tau)
      - Damped oscillatory Prony modes: c_k * exp(-alpha_k * tau) * cos(omega_k * tau)
    Laplace domain:
      L[tau^(beta-1) e^(-mu*tau)](s) = Gamma(beta) / (s + mu)^beta
      L[e^(-alpha*tau) cos(omega*tau)](s) = (s + alpha) / ((s + alpha)^2 + omega^2)
    """

    def generate(self, count: int, seed: int = 42) -> List[Dict[str, Any]]:
        rng = random.Random(seed)
        s = sp.Symbol("s", complex=True)
        candidates = []
        for idx in range(count):
            kernel_type = rng.choice(["fractional_prony", "multi_prony", "pure_fractional"])
            params: Dict[str, Any] = {"kernel_type": kernel_type, "terms": []}
            k_tilde_expr = sp.Integer(0)

            if kernel_type in ("fractional_prony", "pure_fractional"):
                # Fractional exponent beta in (0.15, 0.90) -> genuinely non-local branch cut
                beta = round(rng.uniform(0.15, 0.90), 3)
                mu = round(rng.uniform(0.05, 2.0), 3)
                c_f = round(rng.uniform(-0.8, 1.5), 3)
                if abs(c_f) < 0.05:
                    c_f = 0.25
                gamma_b = round(math.gamma(beta), 6)
                params["terms"].append(
                    {"kind": "fractional", "c": c_f, "beta": beta, "mu": mu}
                )
                k_tilde_expr += sp.Float(c_f * gamma_b) / (s + sp.Float(mu)) ** sp.Float(beta)

            if kernel_type in ("fractional_prony", "multi_prony"):
                n_modes = rng.choice([1, 2])
                for _ in range(n_modes):
                    alpha = round(rng.uniform(0.1, 3.0), 3)
                    # Allow omega=0 occasionally so Equivalence Killer can prove it catches local reductions
                    omega = 0.0 if rng.random() < 0.25 else round(rng.uniform(0.2, 4.0), 3)
                    c_k = round(rng.uniform(-0.6, 1.2), 3)
                    if abs(c_k) < 0.05:
                        c_k = 0.3
                    params["terms"].append(
                        {"kind": "prony", "c": c_k, "alpha": alpha, "omega": omega}
                    )
                    k_tilde_expr += sp.Float(c_k) * (s + sp.Float(alpha)) / (
                        (s + sp.Float(alpha)) ** 2 + sp.Float(omega) ** 2
                    )

            # High-frequency constant offset (triggers renormalization killer when nonzero)
            c_inf = round(rng.choice([0.0, 0.0, 0.0, 0.4]), 3)
            if c_inf != 0.0:
                params["terms"].append({"kind": "delta_contact", "c_inf": c_inf})
                k_tilde_expr += sp.Float(c_inf)

            sig_hash = stable_hash(params)[:8]
            spec = {
                "id": f"MEM-{idx:03d}-{sig_hash}",
                "signature_hash": sig_hash,
                "frontier": "memory_gravity",
                "params": params,
                "laplace_kernel_str": str(k_tilde_expr),
                "inspire_keywords": [
                    "nonlocal gravity",
                    "causal memory kernel",
                    "fractional derivative" if "fractional" in kernel_type else "retarded kernel",
                ],
            }
            candidates.append(spec)
        return candidates


# =============================================================================
# FRONTIER 2: UNMAPPED METRIC-AFFINE HYBRIDS
# =============================================================================
class MetricAffineGenerator:
    """
    Constructs 4D Metric-Affine Gravity (MAG) Lagrangians mixing:
      - R: Ricci scalar of full affine connection
      - T: Torsion vector T_u = T^a_{ua}
      - S: Axial torsion vector S_u = eps_{uabc} T^{abc}
      - Q: Weyl non-metricity vector Q_u = Q_{ua}^a
      - Qt: Secondary non-metricity trace Qt_u = Q^a_{au}
      - q2: Pure-tensor torsion quadratic invariant (q_{abc} q^{abc})
      - Qb2: Pure-tensor non-metricity quadratic invariant (Qb_{abc} Qb^{abc})
      - Kin_T, Kin_Q: Kinetic derivative invariants (d_[u T_v])^2, (d_[u Q_v])^2
      - Cross_TQ_R: Dimension-4 curvature-torsion-nonmetricity coupling R * (T . Q)
      - Cross_Parity: Parity-violating cross-coupling (S . Q) and (S . Qt)
    """

    BASIS_TERMS = [
        "T_sq",          # T_u T^u
        "S_sq",          # S_u S^u
        "Q_sq",          # Q_u Q^u
        "Qt_sq",         # Qt_u Qt^u
        "T_dot_Q",       # T_u Q^u           (vector cross-coupling)
        "T_dot_Qt",      # T_u Qt^u          (vector cross-coupling)
        "Q_dot_Qt",      # Q_u Qt^u          (non-metricity cross)
        "S_dot_Q",       # S_u Q^u           (parity-odd torsion-nonmetricity)
        "S_dot_Qt",      # S_u Qt^u          (parity-odd torsion-nonmetricity)
        "q_dot_Qb",      # q_{abc} Qb^{abc}  (pure-tensor cross-coupling)
        "Kin_T",         # (nabla_[u T_v])^2 (propagating torsion vector)
        "Kin_Q",         # (nabla_[u Q_v])^2 (propagating Weyl vector)
        "Kin_Cross_TQ",  # nabla_[u T_v] nabla^[u Q^v] (kinetic mixing)
        "R_T_dot_Q",     # alpha * R * (T_u Q^u) (non-minimal dim-4 hybrid)
        "Nieh_Yan",      # topological invariant trap for Equivalence Killer
    ]

    def generate(self, count: int, seed: int = 101) -> List[Dict[str, Any]]:
        rng = random.Random(seed)
        candidates = []
        for idx in range(count):
            coeffs: Dict[str, float] = {"R": 1.0}  # Always anchor with Einstein-Hilbert R
            # Guarantee at least 2 cross-couplings between Torsion and Non-Metricity
            cross_pool = [
                "T_dot_Q", "T_dot_Qt", "S_dot_Q", "S_dot_Qt",
                "q_dot_Qb", "Kin_Cross_TQ", "R_T_dot_Q"
            ]
            chosen_cross = rng.sample(cross_pool, k=rng.randint(2, 4))
            other_pool = [t for t in self.BASIS_TERMS if t not in cross_pool]
            chosen_other = rng.sample(other_pool, k=rng.randint(2, 5))
            for term in chosen_cross + chosen_other:
                val = round(rng.choice([-2.0, -1.0, -0.5, 0.5, 1.0, 2.0]) * rng.uniform(0.5, 1.5), 3)
                coeffs[term] = val

            # Inject occasional projective-invariant combinations to test Equivalence Killer
            if rng.random() < 0.2:
                # Projective shift: Q_u -> Q_u - 8*xi, Qt_u -> Qt_u - 2*xi, T_u -> T_u - 3*xi
                # Pure projective combination (Q_u - 4*Qt_u)^2 is projective-invariant
                coeffs = {"R": 1.0, "Q_sq": 1.0, "Q_dot_Qt": -8.0, "Qt_sq": 16.0}

            lagrangian_str = " + ".join(f"({v})*{k}" for k, v in coeffs.items())
            sig_hash = stable_hash(coeffs)[:8]
            spec = {
                "id": f"MAG-{idx:03d}-{sig_hash}",
                "signature_hash": sig_hash,
                "frontier": "metric_affine_hybrid",
                "coeffs": coeffs,
                "lagrangian_str": lagrangian_str,
                "inspire_keywords": [
                    "metric-affine gravity",
                    "torsion non-metricity coupling",
                    "parity violating" if ("S_dot_Q" in coeffs or "S_dot_Qt" in coeffs) else "projective invariance",
                ],
            }
            candidates.append(spec)
        return candidates


# =============================================================================
# FRONTIER 3: EMERGENT GRAVITY FROM UNKNOWN DISCRETE RULES
# =============================================================================
class DiscreteSpacetimeGenerator:
    """
    Generates local graph update genomes and runs micro-simulations on a 3D
    periodic lattice seeded with two topological mass defects (local cliques).
    Measures:
      - Emergent geodesic drift between defects (attraction signal)
      - Spectral dimension d_s from random-walk return probability
      - Forman-Ricci curvature distribution fingerprint
    """

    @staticmethod
    def forman_ricci_edges(G: nx.Graph) -> Dict[tuple, float]:
        """Fast unweighted Forman-Ricci curvature on graph edges (including triangles)."""
        curv = {}
        for u, v in G.edges():
            du, dv = G.degree(u), G.degree(v)
            triangles = len(set(G.neighbors(u)) & set(G.neighbors(v)))
            # Augmented Forman-Ricci curvature: F(e) = 4 - deg(u) - deg(v) + 3 * triangles
            curv[(u, v)] = float(4 - du - dv + 3 * triangles)
        return curv

    @staticmethod
    def spectral_dimensions(G: nx.Graph) -> Tuple[float, float]:
        """Compute mesoscopic and UV spectral dimensions via normalized Laplacian heat kernel."""
        if G.number_of_nodes() == 0 or not nx.is_connected(G):
            return 0.0, 0.0
        L_norm = nx.normalized_laplacian_matrix(G).toarray()
        eigvals = np.maximum(0.0, scipy_eigvalsh(L_norm))

        def _ds_at(tau: float) -> float:
            w = np.exp(-tau * eigvals)
            denom = float(np.sum(w))
            num = float(np.sum(eigvals * w))
            return 2.0 * tau * num / max(1e-15, denom)

        ds_uv = _ds_at(1.0)
        ds_meso = float(np.mean([_ds_at(float(t)) for t in np.linspace(2.2, 3.8, 9)]))
        return round(ds_meso, 4), round(ds_uv, 4)

    @classmethod
    def estimate_spectral_dimension(cls, G: nx.Graph) -> float:
        """Return mesoscopic heat-kernel spectral dimension d_s."""
        ds_meso, _ = cls.spectral_dimensions(G)
        return ds_meso

    def simulate_genome(self, genome: Dict[str, Any], seed: int) -> Dict[str, Any]:
        rng = random.Random(seed)
        # Seed: 4x4x4 periodic 3D cubic lattice (64 nodes)
        G = nx.grid_graph(dim=[4, 4, 4], periodic=True)
        G = nx.convert_node_labels_to_integers(G)
        # Inject two topological mass defects at antipodal nodes (0 and 42)
        defect_a, defect_b = 0, 42
        for d in (defect_a, defect_b):
            nbrs = list(G.neighbors(d))
            for i in range(len(nbrs)):
                for j in range(i + 1, len(nbrs)):
                    G.add_edge(nbrs[i], nbrs[j])
        initial_dist = nx.shortest_path_length(G, defect_a, defect_b)
        steps = genome["steps"]
        curv_bias = genome["curvature_rewire_bias"]
        tri_thresh = genome["triangle_birth_threshold"]
        prune_prob = genome["high_degree_prune_prob"]
        for _ in range(steps):
            curv = self.forman_ricci_edges(G)
            edges = list(curv.keys())
            if not edges:
                break
            # 1. Curvature-driven shortcut creation (local 2-hop closure)
            sample_nodes = rng.sample(list(G.nodes()), k=min(10, G.number_of_nodes()))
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
            # 2. High-degree / negative-curvature edge pruning (preserves connectivity)
            rng.shuffle(edges)
            pruned = 0
            for u, v in edges:
                if pruned >= 4:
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
        final_dist = (
            nx.shortest_path_length(G, defect_a, defect_b)
            if nx.has_path(G, defect_a, defect_b)
            else 999
        )
        final_curv = list(self.forman_ricci_edges(G).values())
        hist, _ = np.histogram(final_curv, bins=[-20, -10, -4, 0, 4, 10, 20], density=True)
        if G.number_of_edges() > 2:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                assort = float(nx.degree_assortativity_coefficient(G))
            if not math.isfinite(assort):
                assort = 0.0
        else:
            assort = 0.0
        ds_meso, ds_uv = self.spectral_dimensions(G)
        return {
            "connected": nx.is_connected(G),
            "initial_defect_dist": initial_dist,
            "final_defect_dist": final_dist,
            "geodesic_contraction": initial_dist - final_dist,
            "spectral_dim": ds_meso,
            "uv_spectral_dim": ds_uv,
            "avg_clustering": round(nx.average_clustering(G), 4),
            "assortativity": round(assort, 4),
            "mean_forman_curvature": round(float(np.mean(final_curv)), 4),
            "curvature_hist": [round(float(x), 4) for x in hist],
            "edge_count": G.number_of_edges(),
        }

    @staticmethod
    def _fitness(metrics: Dict[str, Any]) -> float:
        penalty = 10.0 if (not metrics["connected"] or metrics["edge_count"] > 420) else 0.0
        return (2.0 * metrics["geodesic_contraction"]) - abs(metrics["spectral_dim"] - 3.8) - penalty

    def _make_spec(self, idx: int, genome: Dict[str, Any], metrics: Dict[str, Any]) -> Dict[str, Any]:
        sig_hash = stable_hash(genome)[:8]
        return {
            "id": f"DSC-{idx:03d}-{sig_hash}",
            "signature_hash": sig_hash,
            "frontier": "discrete_spacetime",
            "genome": genome,
            "metrics": metrics,
            "inspire_keywords": [
                "emergent gravity",
                "discrete Ricci curvature",
                "spectral dimension",
            ],
        }

    def generate(self, count: int, seed: int = 303, evolve: bool = False) -> List[Dict[str, Any]]:
        rng = random.Random(seed)
        steps = 22 if evolve else 18
        parents: List[Tuple[float, Dict[str, Any], Dict[str, Any]]] = []
        for idx in range(count):
            genome = {
                "curvature_rewire_bias": round(rng.uniform(-1.5, 1.5), 3),
                "triangle_birth_threshold": round(rng.uniform(0.5, 5.0), 3),
                "high_degree_prune_prob": round(rng.uniform(0.05, 0.85), 3),
                "steps": steps,
                "estimator_v": 2,
            }
            metrics = self.simulate_genome(genome, seed=seed + idx)
            parents.append((self._fitness(metrics), genome, metrics))

        if not evolve:
            return [self._make_spec(idx, g, m) for idx, (_, g, m) in enumerate(parents)]

        parents.sort(key=lambda x: x[0], reverse=True)
        elite_pool = parents[: max(4, count // 3)]
        kept_count = count // 2
        selected: List[Tuple[Dict[str, Any], Dict[str, Any]]] = []
        seen_hashes = set()
        for _, g, m in parents:
            h = stable_hash(g)[:8]
            if h not in seen_hashes:
                seen_hashes.add(h)
                selected.append((g, m))
            if len(selected) >= kept_count:
                break

        offspring_idx = 0
        while len(selected) < count:
            _, parent_g, _ = rng.choice(elite_pool)
            child_g = {
                "curvature_rewire_bias": round(min(2.0, max(-2.0, parent_g["curvature_rewire_bias"] + rng.gauss(0.0, 0.25))), 3),
                "triangle_birth_threshold": round(min(5.0, max(0.3, parent_g["triangle_birth_threshold"] + rng.gauss(0.0, 0.35))), 3),
                "high_degree_prune_prob": round(min(0.90, max(0.02, parent_g["high_degree_prune_prob"] + rng.gauss(0.0, 0.12))), 3),
                "steps": steps,
                "estimator_v": 2,
            }
            h = stable_hash(child_g)[:8]
            if h in seen_hashes:
                offspring_idx += 1
                continue
            seen_hashes.add(h)
            child_m = self.simulate_genome(child_g, seed=seed + 1000 + offspring_idx)
            selected.append((child_g, child_m))
            offspring_idx += 1

        return [self._make_spec(idx, g, m) for idx, (g, m) in enumerate(selected)]


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate novel gravitational physics candidates.")
    parser.add_argument(
        "--frontier",
        choices=["all", "memory_gravity", "metric_affine_hybrid", "discrete_spacetime"],
        default="all",
    )
    parser.add_argument("--count", type=int, default=5, help="Candidates per frontier.")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--evolve", action="store_true", help="Run 2-generation evolutionary tournament for discrete spacetime.")
    parser.add_argument("--out", type=str, default="experiments/candidates.json")
    args = parser.parse_args()
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    results: List[Dict[str, Any]] = []
    if args.frontier in ("all", "memory_gravity"):
        results.extend(MemoryGravityGenerator().generate(args.count, seed=args.seed))
    if args.frontier in ("all", "metric_affine_hybrid"):
        results.extend(MetricAffineGenerator().generate(args.count, seed=args.seed + 100))
    if args.frontier in ("all", "discrete_spacetime"):
        results.extend(DiscreteSpacetimeGenerator().generate(args.count, seed=args.seed + 200, evolve=args.evolve))
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Generated {len(results)} candidates -> {out_path}")


if __name__ == "__main__":
    main()
