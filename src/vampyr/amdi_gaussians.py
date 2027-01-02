"""Two-Gaussian model density: Hartree potential between the centres, AMDI vs native crop.

Density (atomic units), s_i = |r - R_i|:

    rho(r)  = sum_i q_i (alpha_i/pi)^(3/2) exp(-alpha_i s_i^2)
    V_ex(r) = sum_i q_i erf(sqrt(alpha_i) s_i) / s_i          (s_i -> 0: 2 q_i sqrt(alpha_i/pi))
    E_ex    = sum_i q_i^2 sqrt(alpha_i/(2 pi)) + q_1 q_2 erf(kappa D)/D,
    kappa   = sqrt(alpha_1 alpha_2 / (alpha_1 + alpha_2)),

q = (1, 1), alpha = (4, 0.5) bohr^-2, R_{1,2} = -/+ D u / 2. Geometries:
G0 (D=2, x), G1 (D=2, (1,2,3)/sqrt14), G2 (D=4, x), G3 (D=4, (1,2,3)/sqrt14).

Primary observable: RMS of V_m - V_ex on 65 equispaced points
r(t) = R_1 + t (R_2 - R_1), 0.1 <= t <= 0.9, at equal retained independent
coefficients. Secondary: |E_m - E_ex|, potential output tree size, total time
at equal accuracy.

Arms: native ``crop`` (absolute), norm-only collapse (eta=0), graph collapse
(eta=1), all reusing the helium implementation; optionally (phase 3) the
Coulomb indicator c_R = |<V_g, d rho_R>| alone and averaged in percentile rank
with the graph term d_R.

Run ``python -m vampyr.amdi_gaussians --help``.
"""

import argparse
import hashlib
import json
import math
import random
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import erf
from scipy.stats import rankdata

from vampyr import vampyr3d as vp
from vampyr import amdi_graph as ag
from vampyr import amdi_helium as ah
from vampyr.amdi_citation import notify_amdi_use

FOUR_PI = ah.FOUR_PI
Q = (1.0, 1.0)
ALPHA = (4.0, 0.5)
U_OBL = (1.0, 2.0, 3.0)
GEOMS = {
    "G0": {"D": 2.0, "u": (1.0, 0.0, 0.0), "use": "development, convergence, phase-3 decision"},
    "G1": {"D": 2.0, "u": U_OBL, "use": "orientation check"},
    "G2": {"D": 4.0, "u": (1.0, 0.0, 0.0), "use": "separation check"},
    "G3": {"D": 4.0, "u": U_OBL, "use": "combined check"},
}
E_EXPECTED = {2.0: 1.5503061331807837, 4.0: 1.329938742365447}
log = ah.log


# --------------------------------------------------------------------------
# analytic model
# --------------------------------------------------------------------------
def centres(D, u):
    u = np.asarray(u, float)
    u = u / np.linalg.norm(u)
    return -0.5 * D * u, 0.5 * D * u


def V_exact(r, R):
    r = np.atleast_2d(r)
    out = np.zeros(len(r))
    for q, a, Ri in zip(Q, ALPHA, R):
        s = np.linalg.norm(r - Ri, axis=1)
        small = s < 1e-12
        v = np.empty_like(s)
        v[~small] = q * erf(np.sqrt(a) * s[~small]) / s[~small]
        v[small] = 2.0 * q * np.sqrt(a / np.pi)
        out += v
    return out


def E_exact(D):
    kappa = math.sqrt(ALPHA[0] * ALPHA[1] / (ALPHA[0] + ALPHA[1]))
    self_ = sum(q * q * math.sqrt(a / (2 * math.pi)) for q, a in zip(Q, ALPHA))
    mutual = Q[0] * Q[1] * (2 * kappa / math.sqrt(math.pi) if D < 1e-12 else math.erf(kappa * D) / D)
    return self_ + mutual


def analytic_checks():
    out = {}
    for D, e in E_EXPECTED.items():
        out[f"E_ex(D={D:g})"] = {"value": E_exact(D), "expected": e, "diff": E_exact(D) - e}
    kappa = math.sqrt(ALPHA[0] * ALPHA[1] / (ALPHA[0] + ALPHA[1]))
    lim = sum(q * q * math.sqrt(a / (2 * math.pi)) for q, a in zip(Q, ALPHA)) + 2 * kappa / math.sqrt(math.pi)
    out["coincident_limit"] = {"E_ex(D=1e-7)": E_exact(1e-7), "E_ex(0)": E_exact(0.0), "formula": lim,
                               "diff_small_D": E_exact(1e-7) - lim}
    # E_ex depends on D only: rotation invariant by construction; V_ex on the rotated segment is the same function of t
    rng = np.random.default_rng(1)
    t = np.linspace(0.1, 0.9, 65)
    R = centres(2.0, (1, 0, 0))
    v_ref = V_exact(R[0] + t[:, None] * (R[1] - R[0]), R)
    worst = 0.0
    for _ in range(5):
        Rr = centres(2.0, rng.normal(size=3))
        worst = max(worst, float(np.max(np.abs(V_exact(Rr[0] + t[:, None] * (Rr[1] - Rr[0]), Rr) - v_ref))))
    out["segment_V_rotation_invariance_maxdiff"] = worst
    # E_ex vs 1/2 <rho, V_ex> by radial quadrature about centre 1 is checked numerically in the tree validation
    out["ok"] = all(abs(v["diff"]) < 1e-14 for k, v in out.items() if k.startswith("E_ex")) and abs(out["coincident_limit"]["diff_small_D"]) < 1e-10 and worst < 1e-14
    return out


SEED_ALPHA, SEED_PREC = 0.5, 1e-4


def project_density(mra, R, prec):
    """Adaptive projection of each normalised Gaussian on a seeded grid, then exact union-grid sum.

    Started from the 8 roots alone, the adaptive projection can miss part of the
    narrow (alpha=4) Gaussian when its centre lies on a cell boundary of the coarse
    levels: |N-2| then stalls at ~7e-9 (D=4 on the axis) or ~3e-6 (oblique, callable
    projection) whatever the precision. Seeding with the grid of a wide proxy
    Gaussian (alpha=0.5, prec 1e-4) at the same centre removes that blind spot.
    """
    parts = []
    for q, a, Ri in zip(Q, ALPHA, R):
        pos = list(map(float, Ri))
        seed = vp.ScalingProjector(mra, SEED_PREC)(vp.GaussFunc(beta=SEED_ALPHA, alpha=1.0, position=pos))
        f = vp.FunctionTree(mra)
        vp.advanced.copy_grid(f, seed)
        vp.advanced.project(prec, f, vp.GaussFunc(beta=a, alpha=q * (a / np.pi) ** 1.5, position=pos), -1, False)
        parts.append(f)
    return parts[0] + parts[1]


def segment(R, n=65, t0=0.1, t1=0.9):
    t = np.linspace(t0, t1, n)
    return t, R[0] + t[:, None] * (R[1] - R[0])


def eval_tree(f, pts):
    return np.array([f([float(x) for x in p]) for p in pts])


def line_metrics(V, ref):
    v = eval_tree(V, ref["pts"])
    e = v - ref["Vex_pts"]
    ep = v - ref["Vunp_pts"]
    return {"V_rms_seg": float(np.sqrt(np.mean(e**2))), "V_max_seg": float(np.max(np.abs(e))),
            "V_rms_seg_vs_unpruned": float(np.sqrt(np.mean(ep**2))), "V_max_seg_vs_unpruned": float(np.max(np.abs(ep)))}


# --------------------------------------------------------------------------
# phase 3: Coulomb indicator
# --------------------------------------------------------------------------
def coulomb_guide(rho0, eps_g, crop_g):
    """Cheap fixed guide potential from the coarsely cropped input; V_g's local coefficients on rho0's nodes."""
    t0 = time.perf_counter()
    rg = rho0.deepCopy()
    rg.crop(crop_g, True)
    Pg = vp.PoissonOperator(rho0.MRA(), eps_g)
    Vg = Pg(FOUR_PI * rg)
    Vx = Vg + 0.0 * rho0  # union grid: every node of rho0 exists, carrying V_g's (possibly zero) details
    return Vg, Vx, time.perf_counter() - t0


def node_detail_products(rho, Vx, graph):
    """c_j = sum_q <d_jq(rho), d_jq(V_g)> for every vertex j (signed, orthonormal basis)."""
    kp1 = graph.kp1_d
    c = np.zeros(graph.n)
    for j, k in enumerate(graph.keys):
        idx = vp.NodeIndex(k[0], list(k[1:]))
        c[j] = float(np.dot(vp.amdi.node_coefs(rho, idx)[kp1:], vp.amdi.node_coefs(Vx, idx)[kp1:]))
    return c


def family_linear_term(graph, cj, p):
    """<V_g, d rho_R> for the collapse of p: d rho_R = -(details of the children)."""
    return -float(np.sum(cj[graph.children[p]]))


def percentile_rank(x):
    n = len(x)
    if n <= 1:
        return np.zeros(n)
    return (rankdata(x, method="average") - 1.0) / (n - 1.0)


def rank_coulomb(graph, cj, use_graph, max_merges=None):
    """Greedy path: smallest score pruned first. score = pr(c_R) or (pr(c_R) + pr(d_R))/2. Ties: finer level, translation."""
    if use_graph:
        notify_amdi_use()  # graph-guided arm only; the Coulomb-only control stays silent
    t0 = time.perf_counter()
    elig = set(graph.eligible_parents())
    d2c = {}
    path = []
    while elig and (max_merges is None or len(path) < max_merges):
        E = sorted(elig)
        c = np.array([abs(family_linear_term(graph, cj, p)) for p in E])
        score = percentile_rank(c)
        if use_graph:
            for p in E:
                if p not in d2c:
                    d2c[p] = graph.scores(p)[1]
            score = 0.5 * score + 0.5 * percentile_rank(np.array([d2c[p] for p in E]))
        best = min(range(len(E)), key=lambda i: (score[i], graph.tie_key(E[i])))
        p = E[best]
        p2, d2 = graph.scores(p) if use_graph else (float(np.sum(graph.a[graph.children[p]] ** 2)), None)
        R = graph.collapse(p)
        elig.discard(p)
        path.append({"parent": graph.keys[p], "score": float(score[best]), "c": float(c[best]), "p2": float(p2),
                     "d2": None if d2 is None else float(d2)})
        if use_graph:
            touched = set()
            for j in R:
                for nb in graph.faces[j]:
                    if nb >= 0 and graph.alive[nb] and graph.parent[nb] >= 0:
                        touched.add(int(graph.parent[nb]))
            gp = graph.parent[p]
            if gp >= 0:
                touched.add(int(gp))
            for q in touched:
                d2c.pop(q, None)
        gp = int(graph.parent[p])
        if gp >= 0 and graph.eligible(gp):
            elig.add(gp)
    return {"path": path, "rank_time": time.perf_counter() - t0, "graph_time": graph.build_time}


def coulomb_candidate(rho0, n_merges, use_graph, cfg):
    c = rho0.deepCopy()
    if n_merges == 0:
        return c, {"guide_time": 0.0, "graph_time": 0.0, "rank_time": 0.0, "collapse_time": 0.0, "n_merges": 0}
    Vg, Vx, t_guide = coulomb_guide(c, cfg["guide_eps"], cfg["guide_crop"])
    g = ag.BlockGraph(vp.amdi.node_table(c), rho_norm=c.norm())
    t0 = time.perf_counter()
    cj = node_detail_products(c, Vx, g)
    t_proj = time.perf_counter() - t0
    res = rank_coulomb(g, cj, use_graph, max_merges=n_merges)
    t1 = time.perf_counter()
    parents = np.array([p["parent"] for p in res["path"]], dtype=np.int32).reshape(-1, 4)
    vp.amdi.collapse_families_inplace(c, parents)
    return c, {"guide_time": t_guide, "projection_time": t_proj, "graph_time": res["graph_time"], "rank_time": res["rank_time"],
               "collapse_time": time.perf_counter() - t1, "n_merges": len(res["path"])}


# --------------------------------------------------------------------------
# arms, timing
# --------------------------------------------------------------------------
METHODS = ("native", "amdi", "normonly", "coul", "coulgraph")
PHASES = ("guide_time", "projection_time", "graph_time", "rank_time", "collapse_time")


def build_candidate(ref, method, param):
    if method == "native":
        return ah.native_candidate(ref["rho0"], param)
    if method == "amdi":
        return ah.amdi_candidate(ref["rho0"], 1.0, int(param))
    if method == "normonly":
        return ah.amdi_candidate(ref["rho0"], 0.0, int(param))
    if method == "coul":
        return coulomb_candidate(ref["rho0"], int(param), False, ref["cfg"])
    if method == "coulgraph":
        return coulomb_candidate(ref["rho0"], int(param), True, ref["cfg"])
    raise ValueError(method)


def run_once(ref, method, param):
    t0 = time.perf_counter()
    cand, extra = build_candidate(ref, method, param)
    t1 = time.perf_counter()
    V, E = ah.hartree(ref["P"], cand)
    t2 = time.perf_counter()
    t = {"t_compress": t1 - t0, "t_poisson_energy": t2 - t1, "t_total": t2 - t0}
    t.update(extra)
    return cand, V, E, t


def keyset(tree):
    t = vp.amdi.node_table(tree)
    return frozenset((int(s),) + tuple(int(x) for x in l) for s, l in zip(t["scale"], np.asarray(t["translation"]).reshape(-1, 3)))


def keyhash(ks):
    return hashlib.sha1(json.dumps(sorted(ks)).encode()).hexdigest()[:12]


def measure(ref, method, param, repeats, store):
    times = []
    for _ in range(repeats):
        cand, V, E, t = run_once(ref, method, param)
        times.append(t)
    rec = {"method": method, "param": param}
    rec.update(ah.observables(ref, cand, V, E))  # abs_err/dE vs the analytic energy, rel_V_err vs the unpruned potential
    rec["dE_prune"] = E - ref["E_unp"]
    rec.update(line_metrics(V, ref))
    rec["V_nodes"] = ah.tree_counts(V)["n_nodes"]
    ks = keyset(cand)
    store[(method, param)] = ks
    rec["topology_hash"] = keyhash(ks)
    for k in ("t_compress", "t_poisson_energy", "t_total"):
        v = [x[k] for x in times]
        rec[k + "_median"], rec[k + "_min"], rec[k + "_max"] = statistics.median(v), min(v), max(v)
    for k in PHASES + ("n_merges",):
        if k in times[-1]:
            rec[k] = times[-1][k]
    rec["repeats"] = repeats
    return rec


def final_timing(ref, configs, repeats, warmup, seed):
    rng = random.Random(seed)
    for c in configs:
        for _ in range(warmup):
            run_once(ref, c["method"], c["param"])
    samples = {i: [] for i in range(len(configs))}
    vnodes = {}
    for _ in range(repeats):
        order = list(range(len(configs)))
        rng.shuffle(order)
        for i in order:
            c = configs[i]
            _, V, E, t = run_once(ref, c["method"], c["param"])
            t["E"] = E
            vnodes[i] = ah.tree_counts(V)["n_nodes"]
            samples[i].append(t)
    out = []
    for i, c in enumerate(configs):
        s = samples[i]
        rec = dict(c)
        for k in ("t_compress", "t_poisson_energy", "t_total") + PHASES:
            v = [x[k] for x in s if k in x]
            if not v:
                continue
            rec[k + "_median"], rec[k + "_min"], rec[k + "_max"] = statistics.median(v), min(v), max(v)
        rec["E_spread"] = max(x["E"] for x in s) - min(x["E"] for x in s)
        rec["V_nodes"] = vnodes[i]
        rec["repeats"] = repeats
        rec["samples_t_total"] = [x["t_total"] for x in s]
        out.append(rec)
    return out


# --------------------------------------------------------------------------
# per geometry
# --------------------------------------------------------------------------
PRESETS = {
    "smoke": {"order": 5, "box": 20, "big_box": 28, "proj_prec": 1e-5, "eps_poisson": 1e-5, "check_factor": 0.1,
              "run_larger_box": [], "charge_tol": 1e-10, "min_proj_prec": 1e-8, "budgets": [1e-3, 1e-4, 1e-5],
              "native_tols": list(np.logspace(0, -5, 6)), "per_decade": 1, "min_loss_level": 1e-14,
              "sweep_repeats": 1, "final_repeats": 2, "warmup": 1, "guide_eps": 1e-3, "guide_crop": 1e-3, "phase3": False,
              "n_line": 65},
    "full": {"order": 5, "box": 20, "big_box": 32, "proj_prec": 1e-7, "eps_poisson": 1e-6, "check_factor": 0.1,
             "run_larger_box": ["G0", "G2"], "charge_tol": 1e-10, "min_proj_prec": 1e-8, "budgets": [1e-3, 1e-4, 1e-5],
             "native_tols": list(np.logspace(1, -6, 22)), "per_decade": 2, "min_loss_level": 1e-16,
             "sweep_repeats": 1, "final_repeats": 5, "warmup": 1, "guide_eps": 1e-3, "guide_crop": 1e-3, "phase3": False,
             "n_line": 65},
}


def prepare_geometry(name, cfg):
    gm = GEOMS[name]
    R = centres(gm["D"], gm["u"])
    mra = vp.MultiResolutionAnalysis(order=cfg["order"], box=[-cfg["box"], cfg["box"]])
    # the input must satisfy |N-2| <= charge_tol without any correction: tighten the projection if needed
    prec = cfg["proj_prec"]
    tried = []
    while True:
        t0 = time.perf_counter()
        rho0 = project_density(mra, R, prec)
        t_proj = time.perf_counter() - t0
        tried.append({"proj_prec": prec, "N_minus_2": rho0.integrate() - 2.0})
        if abs(rho0.integrate() - 2.0) <= cfg["charge_tol"] or prec <= cfg.get("min_proj_prec", 1e-8):
            break
        log(f"[{name}] |N-2|={abs(rho0.integrate() - 2):.1e} at proj_prec {prec:g}: tightening projection")
        prec *= 0.1
    P = vp.PoissonOperator(mra, cfg["eps_poisson"])
    V0, E0 = ah.hartree(P, rho0)
    t, pts = segment(R, cfg["n_line"])
    E_ex = E_exact(gm["D"])
    ref = {"mra": mra, "rho0": rho0, "P": P, "V_ref": V0, "E_ref": E_ex, "E_unp": E0, "N0": rho0.integrate(),
           "rho0_sqnorm": rho0.squaredNorm(), "V_ref_norm": V0.norm(), "charge_tol": cfg["charge_tol"],
           "pts": pts, "t": t, "Vex_pts": V_exact(pts, R), "cfg": cfg, "R": R}
    ref["Vunp_pts"] = eval_tree(V0, pts)
    lm = line_metrics(V0, ref)
    val = {"D": gm["D"], "u": list(np.asarray(gm["u"]) / np.linalg.norm(gm["u"])), "R1": list(R[0]), "R2": list(R[1]),
           "E_ex": E_ex, "E_unpruned": E0, "E_unpruned_minus_ex": E0 - E_ex, "N0": ref["N0"], "N0_minus_2": ref["N0"] - 2.0,
           "charge_ok": abs(ref["N0"] - 2.0) <= cfg["charge_tol"], "V_rms_seg_unpruned": lm["V_rms_seg"],
           "V_max_seg_unpruned": lm["V_max_seg"], "rho0_counts": ah.tree_counts(rho0), "V_nodes_unpruned": ah.tree_counts(V0)["n_nodes"],
           "projection_time_s": t_proj, "proj_prec_effective": prec, "projection_attempts": tried, "segment_points": [list(p) for p in pts]}
    log(f"[{name}] D={gm['D']} u={val['u']}: N0-2={val['N0_minus_2']:+.2e}  E0={E0:.12f}  E_ex={E_ex:.12f}  "
        f"dE={E0 - E_ex:+.2e}  Vrms={lm['V_rms_seg']:.2e}  nodes={val['rho0_counts']['n_nodes']}")
    return ref, val


def convergence(name, cfg, ref, val):
    """Projection and Poisson tightening (and larger box where configured): total vs pruning-induced resolution."""
    out = {}
    f = cfg["check_factor"]
    R = ref["R"]
    pp = val["proj_prec_effective"]
    rho_t = project_density(ref["mra"], R, pp * f)
    V_t, E_t = ah.hartree(ref["P"], rho_t)
    out["projection"] = {"proj_prec": pp * f, "E": E_t, "dE_vs_main": E_t - ref["E_unp"], "N_minus_2": rho_t.integrate() - 2,
                         "dVrms_vs_main": float(np.sqrt(np.mean((eval_tree(V_t, ref["pts"]) - ref["Vunp_pts"]) ** 2))),
                         "E_minus_ex": E_t - ref["E_ref"]}
    P_t = vp.PoissonOperator(ref["mra"], cfg["eps_poisson"] * f)
    V_t, E_t = ah.hartree(P_t, ref["rho0"])
    out["poisson"] = {"eps": cfg["eps_poisson"] * f, "E": E_t, "dE_vs_main": E_t - ref["E_unp"],
                      "dVrms_vs_main": float(np.sqrt(np.mean((eval_tree(V_t, ref["pts"]) - ref["Vunp_pts"]) ** 2))),
                      "E_minus_ex": E_t - ref["E_ref"],
                      "Vrms_vs_ex": float(np.sqrt(np.mean((eval_tree(V_t, ref["pts"]) - ref["Vex_pts"]) ** 2)))}
    if name in cfg["run_larger_box"]:
        mra_b = vp.MultiResolutionAnalysis(order=cfg["order"], box=[-cfg["big_box"], cfg["big_box"]])
        rho_b = project_density(mra_b, R, val["proj_prec_effective"])
        V_b, E_b = ah.hartree(vp.PoissonOperator(mra_b, cfg["eps_poisson"]), rho_b)
        out["larger_box"] = {"box": cfg["big_box"], "E": E_b, "dE_vs_main": E_b - ref["E_unp"],
                             "dVrms_vs_main": float(np.sqrt(np.mean((eval_tree(V_b, ref["pts"]) - ref["Vunp_pts"]) ** 2)))}
    ch = [abs(v["dE_vs_main"]) for v in out.values()]
    out["E_floor_total"] = max([abs(val["E_unpruned_minus_ex"])] + ch)  # resolution of |E_m - E_ex|
    out["E_floor_pruning"] = max(ch)  # resolution of E_m - E_unpruned
    out["Vrms_floor_total"] = max([val["V_rms_seg_unpruned"]] + [v["dVrms_vs_main"] for v in out.values() if isinstance(v, dict) and "dVrms_vs_main" in v])
    out["Vrms_floor_pruning"] = max(v["dVrms_vs_main"] for v in out.values() if isinstance(v, dict) and "dVrms_vs_main" in v)
    out["supported_budgets"] = [b for b in cfg["budgets"] if out["E_floor_total"] < 0.1 * b]
    log(f"[{name}] convergence: proj dE={out['projection']['dE_vs_main']:+.1e}  Poisson dE={out['poisson']['dE_vs_main']:+.1e}"
        + (f"  box dE={out['larger_box']['dE_vs_main']:+.1e}" if "larger_box" in out else "")
        + f"  E floor (total) {out['E_floor_total']:.1e}  Vrms floor {out['Vrms_floor_total']:.1e}  budgets {out['supported_budgets']}")
    return out


def coulomb_identity_check(ref, cfg, n_check=4):
    """Phase 3, G0: verify the local product against vp.dot and Delta E against the exact identity."""
    rho0 = ref["rho0"]
    Vg, Vx, _ = coulomb_guide(rho0, cfg["guide_eps"], cfg["guide_crop"])
    g = ag.BlockGraph(vp.amdi.node_table(rho0), rho_norm=rho0.norm())
    cj = node_detail_products(rho0, Vx, g)
    E = g.eligible_parents()
    lin_g = {p: family_linear_term(g, cj, p) for p in E}
    order = sorted(E, key=lambda p: (abs(lin_g[p]), g.tie_key(p)))
    picks = sorted({order[min(len(order) - 1, int(round(q * (len(order) - 1))))] for q in np.linspace(0, 1, n_check)})
    V0, E0 = ref["V_ref"], ref["E_unp"]
    rows = []
    for p in picks:
        rm = vp.amdi.collapse_families(rho0, np.array([g.keys[p]], dtype=np.int32))
        d = rm - rho0
        Vm, Em = ah.hartree(ref["P"], rm)
        lin = vp.dot(V0, d)
        quad = 0.5 * vp.dot(d, ref["P"](FOUR_PI * d))
        rows.append({"parent": g.keys[p], "local_c": lin_g[p], "full_dot_Vg": vp.dot(Vg, d), "full_dot_Vx": vp.dot(Vx, d),
                     "dE_direct": Em - E0, "lin_exact_V": lin, "quad": quad, "identity": lin + quad,
                     "lin_guide_over_dE": (lin_g[p] / (Em - E0)) if Em != E0 else None,
                     "quad_over_lin": (quad / lin) if lin != 0 else None})
        log(f"  coulomb check {g.keys[p]}: local {lin_g[p]:+.3e}  vp.dot(Vg,d) {rows[-1]['full_dot_Vg']:+.3e}  "
            f"dE {Em - E0:+.3e}  lin {lin:+.3e}  quad {quad:+.3e}")
    zero = int(sum(1 for p in E if lin_g[p] == 0.0))
    return {"rows": rows, "n_eligible": len(E), "n_zero_c": zero, "guide_nodes": ah.tree_counts(Vg)["n_nodes"]}


def run_geometry(name, cfg, outdir):
    t_start = time.perf_counter()
    gdir = Path(outdir) / name
    gdir.mkdir(parents=True, exist_ok=True)
    ref, val = prepare_geometry(name, cfg)
    meta = {"geometry": name, "config": cfg, "validation": val, "command": " ".join(sys.argv),
            "environment": ah.environment_metadata()}
    if not val["charge_ok"]:
        raise RuntimeError(f"{name}: unpruned charge check failed")
    conv = convergence(name, cfg, ref, val)
    meta["convergence"] = conv
    floor = conv["E_floor_total"]
    budgets = conv["supported_budgets"]
    methods = ["native", "amdi", "normonly"] + (["coul", "coulgraph"] if cfg["phase3"] else [])
    if cfg["phase3"] and name == "G0":
        meta["coulomb_identity_check"] = coulomb_identity_check(ref, cfg)

    store = {}
    rows = []

    def rec(r, phase):
        r["phase"] = phase
        r["geometry"] = name
        rows.append(r)
        log(f"  [{name}:{phase}] {r['method']:9s} {r['param']!s:>22}  nodes={r['n_nodes']:5d}  |dE|={r['abs_err']:.2e}  "
            f"Vrms={r['V_rms_seg']:.2e}  t={r['t_total_median']:.2f}s")
        if not r["charge_ok"]:
            raise RuntimeError(f"charge check failed: {r}")
        return r

    # paths and checkpoints (eta=0 cumulative loss sets the merge counts used by every collapse arm)
    ks, res0, _, _ = ah.path_checkpoints(ref["rho0"], 0.0, cfg["per_decade"], min_loss_level=cfg["min_loss_level"])
    _, res1, _, _ = ah.path_checkpoints(ref["rho0"], 1.0, cfg["per_decade"], min_loss_level=cfg["min_loss_level"])
    n_path = len(res0["path"])
    meta["path_length"] = n_path
    pa, pn = res1["path"], res0["path"]
    meta["first_divergent_merge"] = next((i for i, (x, y) in enumerate(zip(pa, pn)) if x["parent"] != y["parent"]), None)

    r0 = rec(measure(ref, "native", 0.0, cfg["sweep_repeats"], store), "control")
    n0 = r0["n_nodes"]
    for tol in cfg["native_tols"]:
        rec(measure(ref, "native", float(tol), cfg["sweep_repeats"], store), "sweep")
    # same-size targets: node counts actually reached by native crop
    nat_counts = sorted({r["n_nodes"] for r in rows if r["method"] == "native"}, reverse=True)
    same_k = {}
    for n in nat_counts:
        if (n0 - n) % 8 == 0 and 0 <= (n0 - n) // 8 <= n_path:
            same_k[n] = (n0 - n) // 8
    meta["same_size_targets"] = {"native_counts": nat_counts, "reachable": {str(n): k for n, k in same_k.items()},
                                 "unreachable": [n for n in nat_counts if n not in same_k]}
    kset = sorted(set(ks) | set(same_k.values()))
    for m in methods[1:]:
        for k in kset:
            rec(measure(ref, m, int(k), cfg["sweep_repeats"], store), "sweep" if k in ks else "same-size")

    # same-size table
    same = []
    for n, k in same_k.items():
        nat = next(r for r in rows if r["method"] == "native" and r["n_nodes"] == n)
        row = {"n_nodes": n, "n_independent_coefs": nat["n_independent_coefs"], "merges": k,
               "native_param": nat["param"], "native_V_rms_seg": nat["V_rms_seg"], "native_V_max_seg": nat["V_max_seg"],
               "native_abs_err": nat["abs_err"], "native_dE_prune": nat["dE_prune"], "native_V_nodes": nat["V_nodes"]}
        for m in methods[1:]:
            a = next(r for r in rows if r["method"] == m and r["param"] == k)
            row[f"{m}_V_rms_seg"], row[f"{m}_V_max_seg"] = a["V_rms_seg"], a["V_max_seg"]
            row[f"{m}_abs_err"], row[f"{m}_dE_prune"], row[f"{m}_V_nodes"] = a["abs_err"], a["dE_prune"], a["V_nodes"]
            row[f"{m}_n_nodes"] = a["n_nodes"]
            sa, sn = store[(m, k)], store[("native", nat["param"])]
            row[f"{m}_same_cells_as_native"] = sa == sn
            row[f"{m}_symdiff_vs_native"] = len(sa ^ sn)
        if "amdi" in methods and "normonly" in methods:
            row["amdi_vs_normonly_symdiff"] = len(store[("amdi", k)] ^ store[("normonly", k)])
        same.append(row)

    # budgets, matched pairs, final timing
    sweep = {m: [r for r in rows if r["method"] == m] for m in methods}
    table, selected = [], []
    for b in budgets:
        row = {"budget": b}
        for m in methods:
            best = ah.best_qualifying(sweep[m], b)
            row[m] = best
            if best is not None:
                selected.append({"method": m, "param": best["param"], "role": f"best@{b:g}"})
        row["matched"] = {}
        for m in methods[1:]:
            mp = ah.matched_pair(sweep["native"], sweep[m], b, floor)
            row["matched"][m] = mp
            if mp is not None:
                selected.append({"method": "native", "param": mp[1]["param"], "role": f"match-{m}@{b:g}"})
                selected.append({"method": m, "param": mp[2]["param"], "role": f"match@{b:g}"})
        table.append(row)
    selected.append({"method": "native", "param": 0.0, "role": "unpruned"})
    uniq = {}
    for s in selected:
        uniq.setdefault((s["method"], s["param"]), {"method": s["method"], "param": s["param"], "roles": []})["roles"].append(s["role"])
    configs = list(uniq.values())
    log(f"[{name}] final timing of {len(configs)} configurations ({cfg['final_repeats']} interleaved repeats + warm-up)")
    final = final_timing(ref, configs, cfg["final_repeats"], cfg["warmup"], seed=2024)
    lookup = {(f["method"], f["param"]): f for f in final}
    for f in final:
        src = next(r for r in rows if r["method"] == f["method"] and r["param"] == f["param"])
        for k in ("abs_err", "dE", "dE_prune", "V_rms_seg", "V_max_seg", "n_nodes", "n_independent_coefs", "N_minus_N0"):
            f[k] = src[k]
        f["geometry"] = name
    budget_rows = []
    for row in table:
        out = {"geometry": name, "budget": row["budget"]}
        for m in methods:
            best = row[m]
            if best is None:
                continue
            f = lookup[(m, best["param"])]
            out.update({f"{m}_param": best["param"], f"{m}_abs_err": best["abs_err"], f"{m}_t": f["t_total_median"],
                        f"{m}_t_min": f["t_total_min"], f"{m}_t_max": f["t_total_max"], f"{m}_t_compress": f["t_compress_median"],
                        f"{m}_t_poisson": f["t_poisson_energy_median"], f"{m}_n_nodes": best["n_nodes"],
                        f"{m}_n_coefs": best["n_independent_coefs"], f"{m}_V_nodes": f["V_nodes"], f"{m}_V_rms_seg": best["V_rms_seg"]})
        same_point = {}
        for m in methods:
            if row[m] is not None:
                same_point.setdefault(keyhash(store[(m, row[m]["param"])]), []).append(m)
        out["same_tree_groups"] = [v for v in same_point.values() if len(v) > 1]
        for m in methods[1:]:
            mp = row["matched"][m]
            if mp is not None:
                _, n, a, ratio = mp
                out.update({f"match_{m}_native_param": n["param"], f"match_{m}_param": a["param"], f"match_{m}_errs": [n["abs_err"], a["abs_err"]],
                            f"match_{m}_ratio": ratio, f"match_{m}_speed_native_over": lookup[("native", n["param"])]["t_total_median"] / lookup[(m, a["param"])]["t_total_median"]})
        budget_rows.append(out)
    # which budgets select the same point
    meta["budgets_selecting_same_point"] = {m: [r["budget"] for r in budget_rows if r.get(f"{m}_param") is not None and
                                                sum(1 for q in budget_rows if q.get(f"{m}_param") == r.get(f"{m}_param")) > 1] for m in methods}
    meta["wall_time_s"] = time.perf_counter() - t_start
    meta["paths"] = {"eta0": [p["parent"] for p in pn], "eta1": [p["parent"] for p in pa]}

    (gdir / "metadata.json").write_text(json.dumps(ah.to_jsonable(ah.public_paths(meta)), indent=1))
    (gdir / "raw_sweep.json").write_text(json.dumps(ah.to_jsonable(rows), indent=1))
    fields = ["geometry", "method", "param", "phase", "n_nodes", "n_independent_coefs", "V_rms_seg", "V_max_seg", "V_rms_seg_vs_unpruned",
              "V_max_seg_vs_unpruned", "E", "dE", "abs_err", "dE_prune", "N_minus_N0", "charge_ok", "rel_rho_err", "rel_V_err", "V_nodes",
              "topology_hash", "t_compress_median", "t_poisson_energy_median", "t_total_median", "t_total_min", "t_total_max",
              "guide_time", "projection_time", "graph_time", "rank_time", "collapse_time", "n_merges", "repeats"]
    ah.write_csv(gdir / "raw_sweep.csv", rows, fields)
    ah.write_csv(gdir / "same_size.csv", same, sorted({k for r in same for k in r}, key=lambda k: (k != "n_nodes", k)))
    (gdir / "final_timing.json").write_text(json.dumps(ah.to_jsonable(final), indent=1))
    ah.write_csv(gdir / "final_timing.csv", final, sorted({k for r in final for k in r if k != "samples_t_total"},
                                                          key=lambda k: (k not in ("method", "param", "roles"), k)))
    ah.write_csv(gdir / "budgets.csv", budget_rows, ["geometry", "budget"] + sorted({k for r in budget_rows for k in r} - {"geometry", "budget"}))
    write_geometry_md(gdir, name, meta, same, budget_rows, methods)
    log(f"[{name}] done in {meta['wall_time_s']:.0f}s")
    return meta, rows, same, budget_rows, final


NAMES = {"native": "native crop", "amdi": "AMDI η=1", "normonly": "norm-only η=0", "coul": "Coulomb", "coulgraph": "Coulomb+graph"}


def g3(x):
    return "—" if x is None else (f"{x:.3g}" if isinstance(x, float) else str(x))


def write_geometry_md(gdir, name, meta, same, budget_rows, methods):
    v, c = meta["validation"], meta["convergence"]
    L = [f"# {name}: D = {v['D']:g} bohr, u = ({', '.join(f'{x:.4f}' for x in v['u'])})", "",
         f"Unpruned: {v['rho0_counts']['n_nodes']} nodes, N−2 = {v['N0_minus_2']:+.1e}, E = {v['E_unpruned']:.12f}, "
         f"E_ex = {v['E_ex']:.12f}, E−E_ex = {v['E_unpruned_minus_ex']:+.2e} Ha, RMS(V−V_ex) on segment = {v['V_rms_seg_unpruned']:.2e}.",
         f"Resolution: |E−E_ex| floor {c['E_floor_total']:.1e} Ha (pruning-induced floor {c['E_floor_pruning']:.1e}); "
         f"segment RMS floor {c['Vrms_floor_total']:.1e} (pruning-induced {c['Vrms_floor_pruning']:.1e}); supported budgets {c['supported_budgets']}.",
         "", "## Equal size (node counts reached by native crop)", ""]
    hdr = "| nodes | coefs | " + " | ".join(f"{NAMES[m]} RMS(V−V_ex)" for m in methods) + " | " + " | ".join(f"{NAMES[m]} \\|ΔE\\|" for m in methods) + " | " + \
          " | ".join(f"{NAMES[m]} = native cells" for m in methods[1:]) + " |"
    L += [hdr, "|" + "---|" * (2 + 2 * len(methods) + len(methods) - 1)]
    for r in same:
        L.append(f"| {r['n_nodes']} | {r['n_independent_coefs']} | " + " | ".join(g3(r[f'{m}_V_rms_seg']) for m in methods) + " | "
                 + " | ".join(g3(r[f'{m}_abs_err']) for m in methods) + " | "
                 + " | ".join(("yes" if r[f'{m}_same_cells_as_native'] else f"no ({r[f'{m}_symdiff_vs_native']})") for m in methods[1:]) + " |")
    L += ["", f"## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of {meta['config']['final_repeats']} interleaved repeats)", "",
          "| budget | " + " | ".join(f"{NAMES[m]} (param, \\|ΔE\\|, t s, V nodes)" for m in methods) + " | same tree | matched pairs (ratio, t_nat/t_m) |",
          "|" + "---|" * (len(methods) + 3)]
    for r in budget_rows:
        cells = []
        for m in methods:
            if f"{m}_param" in r:
                cells.append(f"{g3(r[f'{m}_param'])}, {r[f'{m}_abs_err']:.3g}, {r[f'{m}_t']:.2f}, {r[f'{m}_V_nodes']}")
            else:
                cells.append("—")
        mp = "; ".join(f"{m}: {r[f'match_{m}_ratio']:.3f}, {r[f'match_{m}_speed_native_over']:.3f}" for m in methods[1:] if f"match_{m}_ratio" in r) or "none"
        L.append(f"| {r['budget']:g} | " + " | ".join(cells) + f" | {r['same_tree_groups']} | {mp} |")
    (gdir / "tables.md").write_text("\n".join(L) + "\n")


# --------------------------------------------------------------------------
STYLE = {"native": ("#257de0", "o"), "amdi": ("#f47230", "s"), "normonly": ("#00b894", "^"), "coul": ("#f2a600", "D"), "coulgraph": ("#ee7fac", "v")}


def _time_ticks(ax, max_labels=7):
    """Readable plain-number labels on a log time axis, whatever its span (no overlapping minor labels)."""
    from matplotlib import ticker

    lo, hi = ax.get_xlim()
    cands = [v * 10.0 ** e for e in range(int(np.floor(np.log10(lo))) - 1, int(np.ceil(np.log10(hi))) + 1)
             for v in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9)]
    inside = [v for v in cands if lo <= v <= hi]
    for subset in ((1,), (1, 2, 5), (1, 1.5, 2, 3, 5, 7), (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9)):
        ticks = [v for v in inside if any(abs(v / 10.0 ** np.floor(np.log10(v)) - m) < 1e-9 for m in subset)]
        if len(ticks) >= 3 or subset[-1] == 9:
            break
    if len(ticks) > max_labels:
        ticks = ticks[:: int(np.ceil(len(ticks) / max_labels))]
    ax.xaxis.set_major_locator(ticker.FixedLocator(ticks))
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(ticker.NullFormatter())
    ax.set_xlim(lo, hi)


def plot(outdir, geoms):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = Path(outdir)
    fig, axs = plt.subplots(2, len(geoms), figsize=(4.2 * len(geoms), 8.2), squeeze=False)
    for j, name in enumerate(geoms):
        gdir = outdir / name
        rows = json.loads((gdir / "raw_sweep.json").read_text())
        final = json.loads((gdir / "final_timing.json").read_text())
        meta = json.loads((gdir / "metadata.json").read_text())
        conv = meta["convergence"]
        methods = [m for m in METHODS if any(r["method"] == m for r in rows)]
        ax = axs[0, j]
        for m in methods:
            col, mk = STYLE[m]
            pts = sorted([r for r in rows if r["method"] == m], key=lambda r: r["n_independent_coefs"])
            ax.plot([r["n_independent_coefs"] for r in pts], [r["V_rms_seg"] for r in pts], color=col, marker=mk, ms=5 if m != "native" else 8,
                    lw=1.2, mfc="none" if m != "native" else col, label=NAMES[m])
        ax.axhline(conv["Vrms_floor_total"], color="0.5", ls=":", lw=1)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(f"{name}: D={meta['validation']['D']:g}, " + ("u=x" if abs(meta['validation']['u'][0] - 1) < 1e-12 else "u=(1,2,3)/√14"), fontsize=10)
        ax.set_xlabel("retained independent coefficients")
        if j == 0:
            ax.set_ylabel("(a) RMS(V − V_ex) on segment, 65 pts (Ha)")
        ax = axs[1, j]
        for m in methods:
            col, mk = STYLE[m]
            pts = [r for r in rows if r["method"] == m and r["abs_err"] > 0]
            ax.scatter([r["t_total_median"] for r in pts], [r["abs_err"] for r in pts], color=col, marker=mk, s=18, alpha=0.35)
            fp = [f for f in final if f["method"] == m]
            if fp:
                ax.errorbar([f["t_total_median"] for f in fp], [f["abs_err"] for f in fp],
                            xerr=[[f["t_total_median"] - f["t_total_min"] for f in fp], [f["t_total_max"] - f["t_total_median"] for f in fp]],
                            fmt=mk, color=col, mec="k", ms=7, capsize=2, label=NAMES[m] + " (re-timed)")
        for b in meta["config"]["budgets"]:
            ax.axhline(b, color="0.7", lw=0.8, ls="--")
        lo = max(min([r["abs_err"] for r in rows if r["abs_err"] > 0] + [conv["E_floor_total"]]) / 5, 1e-13)
        ax.set_ylim(bottom=lo)
        ax.axhspan(lo, conv["E_floor_total"], color="0.92", zorder=0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        _time_ticks(ax)
        ax.set_xlabel("total time (s)")
        if j == 0:
            ax.set_ylabel("(b) |E_H − E_ex| (Ha)")
    axs[0, 0].legend(fontsize=7)
    axs[1, 0].legend(fontsize=7)
    cfgs = geometry_configs(outdir, geoms)
    reps = sorted({c["final_repeats"] for c in cfgs.values()})
    overlap = all(r["amdi_V_rms_seg"] == r["normonly_V_rms_seg"] for g in geoms for r in _read_csv(outdir / g / "same_size.csv"))
    fig.suptitle("Two Gaussians. (a) RMS of V − V_ex on 65 points between the centres vs retained coefficients"
                 + (" (η=1 and η=0 have the same RMS at every level)" if overlap else "")
                 + "; dotted: segment-RMS floor (unpruned RMS or its change on tightening, whichever is larger)\n"
                 "(b) |E − E_ex| vs total time (copy + selection + collapse + Poisson + energy). Faint: single sweep timings; outlined: "
                 f"candidates selected in the sweep and re-timed, median, bars min–max of {'/'.join(map(str, reps))} interleaved repeats. "
                 "Grey: energy floor; dashed: budgets", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(outdir / "gaussians_summary.png", dpi=150)
    fig.savefig(outdir / "gaussians_summary.pdf")
    plt.close(fig)


def _read_csv(path):
    import csv

    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def geometry_configs(outdir, geoms):
    return {g: json.loads((Path(outdir) / g / "metadata.json").read_text())["config"] for g in geoms}


def config_conflicts(a, b):
    """Keys whose values differ between two configurations (compared after JSON normalisation)."""
    na, nb = json.loads(json.dumps(ah.to_jsonable(a))), json.loads(json.dumps(ah.to_jsonable(b)))
    return {k: (na.get(k), nb.get(k)) for k in sorted(set(na) | set(nb)) if na.get(k) != nb.get(k)}


def check_compatible(outdir, geoms):
    """Refuse to aggregate geometries computed with different configurations."""
    cfgs = geometry_configs(outdir, geoms)
    if not cfgs:
        return {}
    g0 = geoms[0]
    bad = {g: config_conflicts(cfgs[g0], c) for g, c in cfgs.items() if config_conflicts(cfgs[g0], c)}
    if bad:
        raise RuntimeError(f"{outdir}: geometries computed with different configurations, not aggregated: {bad}")
    return cfgs[g0]


def run_environments(outdir, geoms):
    """Environment of each geometry (its own metadata, or the run metadata for runs predating per-geometry records)."""
    outdir = Path(outdir)
    rm = json.loads((outdir / "run_metadata.json").read_text()) if (outdir / "run_metadata.json").exists() else {}
    out = {}
    for g in geoms:
        m = json.loads((outdir / g / "metadata.json").read_text())
        env = m.get("environment") or rm.get("environment") or {}
        out[g] = {"source": "geometry metadata" if "environment" in m else "run_metadata.json",
                  "vampyr_commit": (env.get("vampyr_git") or {}).get("commit"), "dirty": (env.get("vampyr_git") or {}).get("dirty"),
                  "omp_num_threads": env.get("omp_num_threads"), "cpu": env.get("cpu_brand")}
    return out


def _parse(v):
    import ast

    if v in ("", None):
        return None
    if v in ("True", "False"):
        return v == "True"
    try:
        return int(v)
    except ValueError:
        pass
    try:
        return float(v)
    except ValueError:
        pass
    try:
        return ast.literal_eval(v)
    except (ValueError, SyntaxError):
        return v


def rebuild_geometry_md(outdir, name):
    """tables.md of one geometry regenerated from its saved CSVs and metadata (no recomputation)."""
    gdir = Path(outdir) / name
    meta = json.loads((gdir / "metadata.json").read_text())
    same = [{k: _parse(v) for k, v in r.items()} for r in _read_csv(gdir / "same_size.csv")]
    budget_rows = [{k: _parse(v) for k, v in r.items() if v != ""} for r in _read_csv(gdir / "budgets.csv")]
    methods = [m for m in METHODS if same and f"{m}_V_rms_seg" in same[0]]
    write_geometry_md(gdir, name, meta, same, budget_rows, methods)


def run_notes(outdir):
    """Free-text conditions of the run that the data cannot show (e.g. other jobs on the machine), from run_notes.txt."""
    p = Path(outdir) / "run_notes.txt"
    return ["**Run notes** (`run_notes.txt`): " + " ".join(p.read_text().split()), ""] if p.exists() else []


def write_summary(outdir, geoms):
    outdir = Path(outdir)
    cfg = check_compatible(outdir, geoms)
    L = ["# Two Gaussians: summary over geometries", ""] + run_notes(outdir) + [
         f"Per-geometry tables (`G*/tables.md`, regenerated from the CSVs). Budget rows show, for each method, the fastest "
         f"candidate within the budget selected in the sweep (one timing) and then re-timed ({cfg.get('final_repeats')} "
         "interleaved repeats): those candidates are not at equal error. Matched pairs are the equal-error comparison; "
         "same-tree flags, error ratios and timing dispersion are in `cross_summary.md`.", ""]
    for name in geoms:
        p = outdir / name / "tables.md"
        if p.exists():
            L += [p.read_text().replace("# ", "## ", 1), ""]
    (outdir / "summary.md").write_text("\n".join(L).rstrip() + "\n")


def cross_summary(outdir, geoms):
    """Counts over the equal-size levels and matched-pair timing, every statement computed from the saved run."""
    outdir = Path(outdir)
    cfg = check_compatible(outdir, geoms)
    f = lambda r, k: float(r[k])
    envs = run_environments(outdir, geoms)
    L = ["# Two Gaussians: cross-geometry summary", ""] + run_notes(outdir) + [
         f"Run directory `{outdir.name}`; configuration identical for {', '.join(geoms)} (final re-timing: {cfg['final_repeats']} "
         f"interleaved repeats after {cfg['warmup']} warm-up; Poisson eps {cfg['eps_poisson']:g}; projection {cfg['proj_prec']:g}).",
         "Environment per geometry: " + "; ".join(f"{g}: commit {str(e['vampyr_commit'])[:7]}{' (dirty)' if e['dirty'] else ''}, "
                                                  f"OMP {e['omp_num_threads']} ({e['source']})" for g, e in envs.items()) + ".", "",
         "Equal-size levels are node counts reached by native crop. The primary observable is the RMS of V − V_ex on the 65 "
         "sampled segment points; equal RMS does not prove equal 3D fields. A segment-RMS difference counts as resolved when "
         "it exceeds 3× the pruning-induced segment-RMS floor of the geometry, estimated on the unpruned tree "
         "(Poisson/projection/box changes of the unpruned potential).", "",
         "| geom | levels | AMDI≠native cells | AMDI better (resolved) | native better (resolved) | AMDI≠norm-only cells | AMDI vs norm-only RMS differs (resolved) | best AMDI/native RMS ratio (level) |",
         "|---|---|---|---|---|---|---|---|"]
    n_lev = n_better = n_worse = 0
    for g in geoms:
        meta = json.loads((outdir / g / "metadata.json").read_text())
        thr = 3 * meta["convergence"]["Vrms_floor_pruning"]
        rows = _read_csv(outdir / g / "same_size.csv")
        diff = [r for r in rows if r["amdi_same_cells_as_native"] == "False"]
        better = [r for r in rows if f(r, "native_V_rms_seg") - f(r, "amdi_V_rms_seg") > thr]
        worse = [r for r in rows if f(r, "amdi_V_rms_seg") - f(r, "native_V_rms_seg") > thr]
        an = [r for r in rows if int(r.get("amdi_vs_normonly_symdiff", 0) or 0) > 0]
        an_res = [r for r in rows if abs(f(r, "amdi_V_rms_seg") - f(r, "normonly_V_rms_seg")) > thr]
        best = min(rows, key=lambda r: f(r, "amdi_V_rms_seg") / f(r, "native_V_rms_seg"))
        n_lev, n_better, n_worse = n_lev + len(rows), n_better + len(better), n_worse + len(worse)
        L.append(f"| {g} | {len(rows)} | {len(diff)} | {len(better)} | {len(worse)} | {len(an)} | {len(an_res)} | "
                 f"{f(best, 'amdi_V_rms_seg') / f(best, 'native_V_rms_seg'):.3f} ({best['n_nodes']} nodes) |")
    L += ["", f"Over the {len(geoms)} curves: {n_better} of {n_lev} levels resolved in favour of the collapse, {n_worse} in favour "
          "of native crop. The levels are measured points along error-vs-size curves (each including the unpruned and the "
          "8-root levels), not independent replicates.", "",
          "Budgets (per method, the fastest candidate within the budget selected in the sweep, then re-timed; median of "
          f"{cfg['final_repeats']} interleaved repeats):", "",
          "| geom | budget | native: \\|ΔE\\|, t | AMDI η=1: \\|ΔE\\|, t | norm-only: \\|ΔE\\|, t | t_nat/t_AMDI | equal error (ratio ≤ 1.10) | same tree |",
          "|---|---|---|---|---|---|---|---|"]
    same_points = []
    for g in geoms:
        rows = _read_csv(outdir / g / "budgets.csv")
        for m in ("native", "amdi", "normonly"):
            ps = [r.get(f"{m}_param") for r in rows]
            if len(rows) > 1 and len(set(ps)) == 1:
                same_points.append(f"{g} {NAMES[m]}")
        for r in rows:
            def cell(m):
                return f"{float(r[m + '_abs_err']):.3g}, {float(r[m + '_t']):.2f} s" if r.get(m + "_t") else "—"
            ratio = float(r["native_t"]) / float(r["amdi_t"]) if r.get("native_t") and r.get("amdi_t") else None
            eq = "—"
            if r.get("native_abs_err") and r.get("amdi_abs_err"):
                en, ea = float(r["native_abs_err"]), float(r["amdi_abs_err"])
                eq = "yes" if max(en, ea) / min(en, ea) <= 1.10 else "no"
            L.append(f"| {g} | {float(r['budget']):g} | {cell('native')} | {cell('amdi')} | {cell('normonly')} | "
                     f"{'—' if ratio is None else f'{ratio:.3f}'} | {eq} | {r['same_tree_groups']} |")
    L += ["", "Methods for which every budget selects the same candidate: " + (", ".join(same_points) or "none") + ".", "",
          f"Matched pairs (equal error: ratio ≤ 1.10, both above the energy floor; t = median [min, max] of {cfg['final_repeats']} "
          "interleaved re-timings):", "",
          "| geom | budget | arm | native param → arm param | nodes nat / arm | \\|ΔE\\| nat / arm | err ratio | min err / floor | same tree | t_nat (s) | t_arm (s) | t_nat/t_arm | ranges overlap |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    same_tree, near_floor, distinct = [], [], []
    spread = {}
    for g in geoms:
        meta = json.loads((outdir / g / "metadata.json").read_text())
        floor = meta["convergence"]["E_floor_total"]
        raw = _read_csv(outdir / g / "raw_sweep.csv")
        fts = _read_csv(outdir / g / "final_timing.csv")
        ft = {(r["method"], float(r["param"])): r for r in fts}
        sp = [(float(r["t_total_max"]) - float(r["t_total_min"])) / float(r["t_total_median"]) for r in fts]
        spread[g] = (min(sp), max(sp))
        for r in _read_csv(outdir / g / "budgets.csv"):
            for m in ("amdi", "normonly"):
                if not r.get(f"match_{m}_param"):
                    continue
                pn, pa = float(r[f"match_{m}_native_param"]), float(r[f"match_{m}_param"])
                rn = next(x for x in raw if x["method"] == "native" and float(x["param"]) == pn)
                ra = next(x for x in raw if x["method"] == m and float(x["param"]) == pa)
                en, ea = float(rn["abs_err"]), float(ra["abs_err"])
                fn, fa = ft[("native", pn)], ft[(m, pa)]
                tn = [float(fn[k]) for k in ("t_total_min", "t_total_median", "t_total_max")]
                ta = [float(fa[k]) for k in ("t_total_min", "t_total_median", "t_total_max")]
                overlap = not (tn[2] < ta[0] or ta[2] < tn[0])
                st = rn["topology_hash"] == ra["topology_hash"]
                tag = (g, float(r["budget"]), NAMES[m], tn[1] / ta[1])
                (same_tree if st else distinct).append(tag)
                if min(en, ea) / floor < 1.10:
                    near_floor.append((g, float(r["budget"]), NAMES[m], min(en, ea) / floor))
                L.append(f"| {g} | {float(r['budget']):g} | {NAMES[m]} | {pn:.3g} → {int(pa)} | {rn['n_nodes']} / {ra['n_nodes']} | {en:.3g} / {ea:.3g} | "
                         f"{max(en, ea) / min(en, ea):.3f} | {min(en, ea) / floor:.2f} | {'yes' if st else 'no'} | "
                         f"{tn[1]:.2f} [{tn[0]:.2f}, {tn[2]:.2f}] | {ta[1]:.2f} [{ta[0]:.2f}, {ta[2]:.2f}] | {tn[1] / ta[1]:.3f} | {'yes' if overlap else 'no'} |")

    def fmt(tags):
        return ", ".join(f"{g} {b:g} {m} ({x:.2f})" for g, b, m, x in tags) or "none"

    L += ["", f"Same-tree matched pairs (both selectors reach the same cells, so t_nat/t_arm measures only the selection overhead "
          f"and timing noise): {fmt(same_tree)}.",
          f"Distinct-tree matched pairs (t_nat/t_arm): {fmt(distinct)}.",
          f"Matched pairs whose smaller error is below 1.10× the energy floor (equal only within the numerical resolution): {fmt(near_floor)}.",
          "Relative spread (max − min)/median of the re-timed configurations: "
          + "; ".join(f"{g} {a * 100:.0f}–{b * 100:.0f} %" for g, (a, b) in spread.items()) + "."]
    (outdir / "cross_summary.md").write_text("\n".join(L) + "\n")


def report(outdir):
    """Tables, summaries and figure regenerated from the saved raw files of one run directory."""
    outdir = Path(outdir)
    done = [g for g in GEOMS if (outdir / g / "raw_sweep.json").exists()]
    check_compatible(outdir, done)
    for g in done:
        rebuild_geometry_md(outdir, g)
    plot(outdir, done)
    write_summary(outdir, done)
    cross_summary(outdir, done)
    return done


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=sorted(PRESETS), default="smoke")
    ap.add_argument("--out", default=None, help="run directory (default: a new results/<mode>-<UTC time> directory)")
    ap.add_argument("--geoms", default="G0,G1,G2,G3")
    ap.add_argument("--phase3", choices=["on", "off"], default=None, help="include the Coulomb-indicator selectors")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=JSON")
    ap.add_argument("--resume", action="store_true", help="add or redo geometries in an existing run directory with the same configuration")
    ap.add_argument("--allow-config-mismatch", action="store_true",
                    help="with --resume: run even if the configuration differs from the stored one (conflicts are recorded; "
                         "the report then refuses to aggregate the incompatible geometries)")
    ap.add_argument("--report-only", "--plot-only", dest="report_only", action="store_true",
                    help="regenerate tables, summaries and figure from the saved raw files of --out")
    a = ap.parse_args(argv)
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    if a.report_only:
        if not a.out:
            ap.error("--report-only needs --out")
        done = report(Path(a.out))
        log(f"report regenerated for {done} in {a.out}")
        return
    out = Path(a.out or f"benchmarks/amdi_gaussians/results/{a.mode}-{stamp}")
    geoms = a.geoms.split(",")
    existing = [g for g in GEOMS if (out / g / "raw_sweep.json").exists()]
    if existing and not a.resume:
        ap.error(f"{out} already holds results for {existing}; choose a new --out, or pass --resume to add geometries "
                 "with the same configuration")
    out.mkdir(parents=True, exist_ok=True)
    cfg = dict(PRESETS[a.mode])
    for s_ in a.set:
        k, v = s_.split("=", 1)
        cfg[k] = json.loads(v)
    if a.phase3 is not None:
        cfg["phase3"] = a.phase3 == "on"
    locked = out / "locked_config.json"
    conflicts = {}
    if a.resume:
        stored = json.loads(locked.read_text()) if locked.exists() else (geometry_configs(out, existing[:1]).get(existing[0]) if existing else None)
        if stored is not None:
            conflicts = config_conflicts(stored, cfg)
            if conflicts and not a.allow_config_mismatch:
                ap.error(f"configuration differs from the one stored in {out}: {conflicts}. Use the same --mode/--set options, "
                         "or --allow-config-mismatch to record the conflict (the report will not aggregate such results)")
    run_meta = {"command": " ".join(sys.argv), "environment": ah.environment_metadata(), "analytic_checks": analytic_checks(),
                "config": cfg, "geometries": geoms, "resume": a.resume, "config_conflicts": conflicts}
    log(f"analytic checks: {json.dumps(run_meta['analytic_checks'])}")
    meta_name = "run_metadata.json" if not (out / "run_metadata.json").exists() else f"run_metadata.resume-{stamp}.json"
    (out / meta_name).write_text(json.dumps(ah.to_jsonable(ah.public_paths(run_meta)), indent=1))
    for name in geoms:
        run_geometry(name, cfg, out)
        if name == "G0" and not locked.exists():
            locked.write_text(json.dumps(ah.to_jsonable(cfg), indent=1))
        try:
            report(out)
        except Exception as e:  # incompatible geometries are not aggregated
            log(f"report not generated: {e}")


if __name__ == "__main__":
    main()
