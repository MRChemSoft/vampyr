"""First divergent collapse choices (eta=0 vs eta=1): frozen helium, or a two-Gaussian geometry with --gaussian.

Question: given the same density and the same set of admissible collapses,
does choosing the family preferred by the graph (eta=1) instead of the one
preferred by the norm alone (eta=0) change the potential or the Hartree energy
by more than the numerical precision can resolve?

Procedure (phase 1 of the follow-up study):

* reload the frozen density ``rho0.tree`` of the archived full run, check its
  integral, tree size and E_ref against the archived metadata;
* walk the eta=0 path; at every state rank all eligible families under both
  policies (full rescoring, same tie rule as the benchmark) and record where
  the two choices differ;
* at the first disagreements (and at the first disagreement after 25/50/75 %
  of the path) fork the *same* state T into one copy per policy, apply exactly
  one collapse each, and measure V_m = P((4 pi) rho_m), E_m = <rho_m, V_m>/2,
  field differences and the exact identity
  Delta E = <V_T, d rho> + 1/2 <d rho, K d rho>;
* repeat with a tighter Poisson operator (same densities) and classify each
  paired difference as resolved only if it exceeds three times both the change
  on tightening and the estimated roundoff.

Run ``python -m vampyr.amdi_divergence --help``.
"""

import argparse
import hashlib
import itertools
import os
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from vampyr import vampyr3d as vp
from vampyr import amdi_graph as ag
from vampyr import amdi_helium as ah
from vampyr.amdi_citation import notify_amdi_use

EPS_MACH = np.finfo(float).eps
log = ah.log


# --------------------------------------------------------------------------
# instrumented selector
# --------------------------------------------------------------------------
def state_ranking(graph):
    """Scores of every eligible family in the current state, for eta=0 and eta=1.

    Same quantities and the same deterministic tie rule as ``ag.rank_collapses``:
    order by (s_R, finer level first, lexicographic translation).
    The eta=1 ranking is graph-guided AMDI use and shows the citation notice once per process.
    """
    notify_amdi_use()
    rows = []
    for p in graph.eligible_parents():
        p2, d2 = graph.scores(p)
        rows.append({"idx": int(p), "key": graph.keys[p], "tie": graph.tie_key(p), "p2": p2, "d2": d2,
                     "s0": float(np.sqrt(p2)), "s1": float(np.sqrt(p2 + d2))})
    order0 = sorted(range(len(rows)), key=lambda i: (rows[i]["s0"], rows[i]["tie"]))
    order1 = sorted(range(len(rows)), key=lambda i: (rows[i]["s1"], rows[i]["tie"]))
    return rows, order0, order1


def rel_gap(a, b):
    m = max(abs(a), abs(b))
    return abs(a - b) / m if m > 0 else 0.0


def symmetry_group_for(gaussian=None):
    """Point group of the *input* density and box: O_h for helium, C4v about x for two Gaussians on x, none otherwise."""
    if gaussian is None:
        return "Oh"
    from vampyr import amdi_gaussians as gs

    return "C4v_x" if tuple(gs.GEOMS[gaussian]["u"]) == (1.0, 0.0, 0.0) else "none"


def symmetry_images(key, group):
    """Images of a node under the point group of the input density + box about the box centre.

    The group is that of the unpruned input: a sequence of collapses may already have
    broken it, so two images are "equivalent under the input symmetry", which does not
    by itself prove that the current state is invariant.

    "Oh" (helium, 48 operations); "C4v_x" (two different Gaussians on the x axis:
    permutations of y,z and reflections of y,z only).

    Translations at scale n index cells [l, l+1] * h_n with the box symmetric
    about 0 (roots at translation -1 and 0), so a reflection maps l -> -l-1.
    """
    if group not in ("Oh", "C4v_x", "none"):
        raise ValueError(f"unknown symmetry group {group!r}")
    s, l = key[0], key[1:]
    out = set()
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            if group == "C4v_x" and (perm[0] != 0 or signs[0] < 0):
                continue
            if group == "none" and (perm != (0, 1, 2) or min(signs) < 0):
                continue
            out.add((s,) + tuple(l[perm[d]] if signs[d] > 0 else -l[perm[d]] - 1 for d in range(3)))
    return out


def order_independence_check(mra, n_steps=25, n_perm=5, seed=3):
    """Same state + same scores -> same choice, whatever the enumeration order of the node table."""
    P = vp.ScalingProjector(mra, 1e-4)
    f = P(lambda r: np.exp(-3.0 * ((r[0] - 0.21) ** 2 + (r[1] + 0.13) ** 2 + r[2] ** 2))
          + 0.5 * np.exp(-1.0 * ((r[0] + 1.1) ** 2 + r[1] ** 2 + (r[2] - 0.4) ** 2)))
    t = vp.amdi.node_table(f)
    rng = np.random.default_rng(seed)

    def walk(table):
        g = ag.BlockGraph(table, rho_norm=f.norm())
        seq = []
        for _ in range(n_steps):
            rows, o0, o1 = state_ranking(g)
            if not rows:
                break
            c0, c1 = rows[o0[0]]["key"], rows[o1[0]]["key"]
            seq.append((c0, c1, [rows[i]["key"] for i in o0], [rows[i]["key"] for i in o1]))
            g.collapse(rows[o0[0]]["idx"])
        return seq

    ref = walk(t)
    ok = True
    for _ in range(n_perm):
        perm = rng.permutation(len(t["scale"]))
        tp = {k: (np.asarray(v)[perm] if isinstance(v, np.ndarray) and len(v) == len(perm) else v) for k, v in t.items()}
        ok = ok and walk(tp) == ref
    n_dis = sum(1 for c0, c1, _, _ in ref if c0 != c1)
    return {"n_nodes": len(t["scale"]), "n_steps": len(ref), "n_permutations": n_perm, "identical": bool(ok),
            "n_disagreements_on_small_tree": n_dis}


# --------------------------------------------------------------------------
# reference
# --------------------------------------------------------------------------
def load_reference(ref_dir):
    ref_dir = Path(ref_dir)
    missing = [f for f in ("metadata.json", "paths.json", "rho0.tree") if not (ref_dir / f).exists()]
    if missing:
        raise FileNotFoundError(
            f"{ref_dir}: missing {', '.join(missing)}. The frozen helium density (rho0.tree, not tracked by git) is written by "
            f"the full helium run: python -m vampyr.amdi_helium --mode full --out {ref_dir} "
            "(benchmarks/amdi_helium/run_all.sh); its metadata must match the archived reference.")
    meta = json.loads((ref_dir / "metadata.json").read_text())
    cfg = meta["config"]
    mra = vp.MultiResolutionAnalysis(order=cfg["order"], box=[-cfg["box"], cfg["box"]])
    rho0 = vp.FunctionTree(mra)
    rho0.loadTree(str(ref_dir / "rho0"))
    P = vp.PoissonOperator(mra, cfg["eps_poisson"])
    V_ref, E_ref = ah.hartree(P, rho0)
    counts = ah.tree_counts(rho0)
    arch = meta["reference"]
    check = {
        "N0": rho0.integrate(),
        "N0_archived": arch["density"]["N0"],
        "E_ref": E_ref,
        "E_ref_archived": arch["E_ref"],
        "E_ref_diff": E_ref - arch["E_ref"],
        "counts": counts,
        "counts_archived": arch["rho0_counts"],
        "counts_match": counts == arch["rho0_counts"],
        "mra": {"order": cfg["order"], "box": cfg["box"], "eps_poisson": cfg["eps_poisson"]},
        "archived_environment": {k: meta["environment"].get(k) for k in ("vampyr_git", "mrcpp_git", "mrcpp_source")},
    }
    check["ok"] = bool(check["counts_match"] and abs(check["N0"] - check["N0_archived"]) <= 1e-14
                       and abs(check["E_ref_diff"]) <= 1e-12 and abs(check["N0"] - 2.0) <= 1e-10)
    return {"mra": mra, "rho0": rho0, "P": P, "V_ref": V_ref, "E_ref": E_ref, "cfg": cfg, "meta": meta}, check


# --------------------------------------------------------------------------
# walk along the eta=0 path
# --------------------------------------------------------------------------
def walk_states(rho0, archived_path=None, n_quartile_candidates=True):
    g = ag.BlockGraph(vp.amdi.node_table(rho0), rho_norm=rho0.norm())
    states = []
    k = 0
    while True:
        rows, o0, o1 = state_ranking(g)
        if not rows:
            break
        r0, r1 = rows[o0[0]], rows[o1[0]]
        st = {
            "k": k,
            "n_eligible": len(rows),
            "c0": r0["key"], "c1": r1["key"],
            "agree": r0["key"] == r1["key"],
            "p2_c0": r0["p2"], "p2_c1": r1["p2"], "d2_c0": r0["d2"], "d2_c1": r1["d2"],
            # margin of each policy to its own runner-up
            "margin0_runnerup": (rows[o0[1]]["s0"] - r0["s0"]) if len(rows) > 1 else None,
            "margin1_runnerup": (rows[o1[1]]["s1"] - r1["s1"]) if len(rows) > 1 else None,
            "runnerup0": rows[o0[1]]["key"] if len(rows) > 1 else None,
            "runnerup1": rows[o1[1]]["key"] if len(rows) > 1 else None,
            # how much each policy prefers its choice over the other policy's choice
            "pref0": r1["s0"] - r0["s0"], "pref0_rel": rel_gap(r1["s0"], r0["s0"]),
            "pref1": r0["s1"] - r1["s1"], "pref1_rel": rel_gap(r0["s1"], r1["s1"]),
            "rank_of_c1_under_eta0": next(j for j, i in enumerate(o0) if rows[i]["key"] == r1["key"]),
            "rank_of_c0_under_eta1": next(j for j, i in enumerate(o1) if rows[i]["key"] == r0["key"]),
        }
        if archived_path is not None and k < len(archived_path):
            st["matches_archived"] = tuple(archived_path[k]["parent"]) == r0["key"]
        if k == 0 or not st["agree"]:
            st["ranking0"] = [(rows[i]["key"], rows[i]["p2"], rows[i]["d2"]) for i in o0]
            st["top1"] = [(rows[i]["key"], rows[i]["s1"]) for i in o1[:5]]
        states.append(st)
        g.collapse(r0["idx"])
        k += 1
    return states


def classify_choice(st, group, tie_rel=1e-9):
    """agree / sites equivalent under the input symmetry / numerical tie / different decision."""
    if st["agree"]:
        return "agree"
    sym = st["c1"] in symmetry_images(st["c0"], group)
    tie = st["pref0_rel"] <= tie_rel or st["pref1_rel"] <= tie_rel
    if sym:
        return "input-symmetry-equivalent sites" + (" (tied score)" if tie else "")
    if tie:
        return "numerical tie"
    return "different decision"


# --------------------------------------------------------------------------
# measurement of one common state and its alternatives
# --------------------------------------------------------------------------
def fields(P, rho):
    V, E = ah.hartree(P, rho)
    return V, E


def measure_state(ref, path0, k, alts, P_main, P_tight, tags):
    """Common state T = rho0 with the first k eta=0 collapses; one collapse per alternative."""
    rho0 = ref["rho0"]
    parents = np.array([p["parent"] for p in path0[:k]], dtype=np.int32).reshape(-1, 4)
    T = vp.amdi.collapse_families(rho0, parents) if k else rho0.deepCopy()
    cT = ah.tree_counts(T)
    out = []
    ops = {"main": P_main}
    if P_tight is not None:
        ops["tight"] = P_tight
    VT, ET = {}, {}
    t0 = time.perf_counter()
    for lab, P in ops.items():
        VT[lab], ET[lab] = fields(P, T)
    log(f"  state k={k}: T has {cT['n_nodes']} nodes, E_T(main)={ET['main']:.13f}  ({time.perf_counter() - t0:.1f}s)")
    for tag, key in zip(tags, alts):
        rm = vp.amdi.collapse_families(T, np.array([key], dtype=np.int32))
        cm = ah.tree_counts(rm)
        d = rm - T
        row = {
            "k": k, "alternative": tag, "parent": key,
            "parent_level": key[0], "parent_translation": list(key[1:]),
            "T_nodes": cT["n_nodes"], "rho_m_nodes": cm["n_nodes"],
            "dof_T": cT["n_independent_coefs"], "dof_m": cm["n_independent_coefs"],
            "dof_removed": cT["n_independent_coefs"] - cm["n_independent_coefs"],
            "N_m": rm.integrate(), "N_m_minus_2": rm.integrate() - 2.0,
            "drho_norm": d.norm(),
            "drho_norm_from_norms": math.sqrt(max(T.squaredNorm() - rm.squaredNorm(), 0.0)),
            "E_ref": ref["E_ref"],
        }
        for lab, P in ops.items():
            t1 = time.perf_counter()
            Vm, Em = fields(P, rm)
            # exact identity: Delta E = <V_T, d> + 1/2 <d, K d>
            Kd = P(ah.FOUR_PI * d)
            lin = vp.dot(VT[lab], d)
            quad = 0.5 * vp.dot(d, Kd)
            row.update({
                f"E_T_{lab}": ET[lab], f"E_m_{lab}": Em,
                f"dE_mT_{lab}": Em - ET[lab], f"dE_mref_{lab}": Em - ref["E_ref"],
                f"lin_{lab}": lin, f"quad_{lab}": quad, f"dE_identity_{lab}": lin + quad,
                f"dV_mT_{lab}": (Vm - VT[lab]).norm(),
                f"V_m_err_vs_ref_{lab}": (Vm - ref["V_ref"]).norm() if lab == "main" else None,
                f"V_m_nodes_{lab}": ah.tree_counts(Vm)["n_nodes"],
                f"V_T_nodes_{lab}": ah.tree_counts(VT[lab])["n_nodes"],
                f"t_{lab}": time.perf_counter() - t1,
            })
            # roundoff estimates (inner products of n stored coefficients)
            n_dot = cm["n_stored_coefs"]
            row[f"roundoff_E_{lab}"] = EPS_MACH * abs(Em) * math.sqrt(n_dot)
            row[f"roundoff_id_{lab}"] = EPS_MACH * (abs(lin) + abs(quad)) * math.sqrt(n_dot)
            row[f"roundoff_V_{lab}"] = EPS_MACH * Vm.norm() * math.sqrt(ah.tree_counts(Vm)["n_stored_coefs"])
        row["charge_ok"] = abs(row["N_m_minus_2"]) <= 1e-10
        log(f"    {tag:10s} {key}  |drho|={row['drho_norm']:.3e}  dE_mT={row['dE_mT_main']:+.3e}  "
            f"identity={row['dE_identity_main']:+.3e}  |dV|={row['dV_mT_main']:.3e}  N-2={row['N_m_minus_2']:+.1e}")
        out.append(row)
    return out


def apply_on_grid(P, inp, grid, eps):
    """P(inp) with the output grid seeded by `grid` (compatible basis: the output resolves every node of `grid`)."""
    out = vp.FunctionTree(inp.MRA())
    vp.advanced.copy_grid(out, grid)
    vp.advanced.apply(eps, out, P, inp, -1, False)
    return out


def identity_pass(ref, path0, k, alts, tags, ops):
    """Delta E = <V_T, d> + 1/2 <d, K d> with V_T and K d resolved on the grids of T and d.

    The adaptive outputs P(4 pi T) and P(4 pi d) are coarser than the nodes where the
    pure-detail d lives, so their inner products with d vanish or are roundoff of the
    subtraction; seeding the output grid with the input grid makes them measurable.
    """
    rho0 = ref["rho0"]
    parents = np.array([p["parent"] for p in path0[:k]], dtype=np.int32).reshape(-1, 4)
    T = vp.amdi.collapse_families(rho0, parents) if k else rho0.deepCopy()
    VT = {lab: apply_on_grid(P, ah.FOUR_PI * T, T, eps) for lab, (P, eps) in ops.items()}
    rows = []
    for tag, key in zip(tags, alts):
        rm = vp.amdi.collapse_families(T, np.array([key], dtype=np.int32))
        d = rm - T
        row = {"k": k, "alternative": tag, "parent": key, "drho_norm": d.norm()}
        for lab, (P, eps) in ops.items():
            Kd = apply_on_grid(P, ah.FOUR_PI * d, d, eps)
            lin, quad = vp.dot(VT[lab], d), 0.5 * vp.dot(d, Kd)
            row.update({f"lin_grid_{lab}": lin, f"quad_grid_{lab}": quad, f"dE_identity_grid_{lab}": lin + quad,
                        f"Kd_nodes_{lab}": ah.tree_counts(Kd)["n_nodes"], f"VT_grid_nodes_{lab}": ah.tree_counts(VT[lab])["n_nodes"]})
        log(f"    identity on grid {tag:12s} {key}: lin {row['lin_grid_main']:+.3e} quad {row['quad_grid_main']:+.3e}"
            + (f" | tight lin {row['lin_grid_tight']:+.3e} quad {row['quad_grid_tight']:+.3e}" if "tight" in ops else ""))
        rows.append(row)
    return rows


def _atomic_write(path, text):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, path)


def identity_fingerprint(out_dir, k, sel, eps_main, eps_tight):
    """What a per-state identity result depends on, read from the archived first pass in out_dir.

    Input reference (helium E_ref / Gaussian E_unpruned and node counts), the eta=0 path up to k,
    the candidate list of the state and both Poisson precisions.
    """
    out_dir = Path(out_dir)
    meta = json.loads((out_dir / "metadata.json").read_text())
    states = json.loads((out_dir / "states.json").read_text())
    rc = meta.get("reference_check", {})
    if "validation" in rc:
        inp = {"gaussian": rc.get("gaussian"), "E_unpruned": rc["validation"]["E_unpruned"], "counts": rc["validation"]["rho0_counts"]}
    else:
        inp = {"E_ref": rc.get("E_ref"), "counts": rc.get("counts")}
    path_k = [list(s["c0"]) for s in states[:k]]
    return {"input": inp, "k": int(k),
            "path_sha1": hashlib.sha1(json.dumps(path_k).encode()).hexdigest(),
            "candidates": [[a["alternative"], list(a["parent"])] for a in sel],
            "eps_main": float(eps_main), "eps_tight": float(eps_tight)}


def identity_state_file(out_dir, k):
    return Path(out_dir) / "identity_states" / f"k{int(k):05d}.json"


def save_identity_state(out_dir, k, rows, fingerprint):
    f = identity_state_file(out_dir, k)
    f.parent.mkdir(parents=True, exist_ok=True)
    _atomic_write(f, json.dumps(ah.to_jsonable({"fingerprint": fingerprint, "rows": rows}), indent=1))


def load_identity_states(out_dir, expected=None):
    """All per-state identity results of out_dir, one per state; refuse states whose fingerprint differs.

    ``expected`` maps k -> fingerprint of the current invocation; a stored state with another
    fingerprint (different input, path, candidates or precisions) is not aggregated.
    """
    d = Path(out_dir) / "identity_states"
    rows, conflicts = [], []
    for f in sorted(d.glob("k*.json")) if d.exists() else []:
        blob = json.loads(f.read_text())
        k = blob["fingerprint"]["k"]
        if expected is not None and k in expected and blob["fingerprint"] != ah.to_jsonable(expected[k]):
            conflicts.append(k)
            continue
        rows += blob["rows"]
    if conflicts:
        raise RuntimeError(f"identity results in {d} for states {conflicts} were computed with a different input, path, "
                           "candidate list or precision; move them away before aggregating")
    return rows


def import_legacy_identity(out_dir, eps_main, eps_tight):
    """Move rows of a pre-resume identity_on_grid.json/csv into per-state files (once, only for missing states)."""
    import ast
    import csv as _csv

    out_dir = Path(out_dir)
    if (out_dir / "identity_on_grid.json").exists():
        rows = json.loads((out_dir / "identity_on_grid.json").read_text())
    elif (out_dir / "identity_on_grid.csv").exists():
        rows = []
        for r in _csv.DictReader(open(out_dir / "identity_on_grid.csv", newline="")):
            row = {}
            for key, v in r.items():
                if key == "alternative":
                    row[key] = v
                elif key == "parent":
                    row[key] = list(ast.literal_eval(v))
                elif key == "k" or key.endswith("_nodes_main") or key.endswith("_nodes_tight"):
                    row[key] = int(v)
                else:
                    row[key] = float(v)
            rows.append(row)
    else:
        return []
    alts = json.loads((out_dir / "alternatives.json").read_text())
    done = []
    for k in sorted({r["k"] for r in rows}):
        if identity_state_file(out_dir, k).exists():
            continue
        sel = [a for a in alts if a["k"] == k]
        save_identity_state(out_dir, k, [r for r in rows if r["k"] == k], identity_fingerprint(out_dir, k, sel, eps_main, eps_tight))
        done.append(k)
    return done


def run_identity_pass(ref_dir, out_dir, gaussian=None, eps_tight_factor=0.1, only_states=None):
    """Second pass over the states already measured in out_dir/alternatives.json.

    Each state is saved on its own (identity_states/kNNNNN.json, written atomically) with the
    fingerprint of its input; the aggregate files are rebuilt from every stored compatible state,
    so successive invocations with different --states accumulate and a repeated state is replaced.
    """
    out_dir = Path(out_dir)
    alts = json.loads((out_dir / "alternatives.json").read_text())
    states = json.loads((out_dir / "states.json").read_text())
    meta = json.loads((out_dir / "metadata.json").read_text())
    path0 = [{"parent": tuple(s["c0"])} for s in states]
    if gaussian:
        ref, _ = gaussian_reference(gaussian)
        E_in = ref["E_unp"]
        E_arch = meta["reference_check"]["validation"]["E_unpruned"]
    else:
        ref, _ = load_reference(ref_dir)
        E_in, E_arch = ref["E_ref"], meta["reference_check"]["E_ref"]
    if E_in != E_arch:
        raise RuntimeError(f"input energy {E_in!r} differs from the first pass in {out_dir} ({E_arch!r})")
    eps = ref["cfg"]["eps_poisson"]
    eps_t = eps * eps_tight_factor
    if "eps_main" in meta and (meta["eps_main"] != eps or meta.get("eps_tight") != eps_t):
        raise RuntimeError(f"Poisson precisions {eps}, {eps_t} differ from the first pass ({meta['eps_main']}, {meta.get('eps_tight')})")
    imported = import_legacy_identity(out_dir, eps, eps_t)
    if imported:
        log(f"imported earlier identity rows for states {imported} into {out_dir / 'identity_states'}")
    ops = {"main": (ref["P"], eps), "tight": (vp.PoissonOperator(ref["mra"], eps_t), eps_t)}
    ks = sorted({a["k"] for a in alts})
    expected = {k: identity_fingerprint(out_dir, k, [a for a in alts if a["k"] == k], eps, eps_t) for k in ks}
    load_identity_states(out_dir, expected)  # fail early on incompatible stored states
    for k in ks:
        if only_states is not None and k not in only_states:
            continue
        sel = [a for a in alts if a["k"] == k]
        log(f"== identity pass, state k={k}")
        rows_k = identity_pass(ref, path0, k, [tuple(a["parent"]) for a in sel], [a["alternative"] for a in sel], ops)
        save_identity_state(out_dir, k, rows_k, expected[k])
        _identity_outputs(out_dir, load_identity_states(out_dir, expected))
    return _identity_outputs(out_dir, load_identity_states(out_dir, expected))


def _identity_outputs(out_dir, rows):
    rows = sorted(rows, key=lambda r: (r["k"], r["alternative"] != "eta0", r["alternative"] != "eta1", r["alternative"]))
    # paired differences of the identity on the grid, eta1 - eta0 and candidates - eta0
    pairs = []
    for k in sorted({r["k"] for r in rows}):
        rs = [r for r in rows if r["k"] == k]
        a = next(r for r in rs if r["alternative"] == "eta0")
        for b in rs:
            if b is a:
                continue
            pr = {"k": k, "pair": f"{b['alternative']}-eta0", "parent_a": a["parent"], "parent_b": b["parent"]}
            for lab in ("main", "tight"):
                pr[f"dE_id_{lab}"] = b[f"dE_identity_grid_{lab}"] - a[f"dE_identity_grid_{lab}"]
            pr["change"] = pr["dE_id_tight"] - pr["dE_id_main"]
            # roundoff of the inner products: eps * |term| * sqrt(n) is negligible here; use the larger of the two estimates
            pr["roundoff"] = EPS_MACH * math.sqrt(1e7) * max(abs(a["lin_grid_main"]) + abs(a["quad_grid_main"]), abs(b["lin_grid_main"]) + abs(b["quad_grid_main"]))
            pr["resolved"], pr["threshold"] = resolved(pr["dE_id_main"], pr["change"], pr["roundoff"])
            pairs.append(pr)
    for name, data, first in (("identity_on_grid", rows, ("k", "alternative", "parent")), ("identity_pairs", pairs, ("k", "pair"))):
        tmp = out_dir / f"{name}.csv.tmp"
        ah.write_csv(tmp, data, sorted({k for r in data for k in r}, key=lambda k: (k not in first, k)))
        os.replace(tmp, out_dir / f"{name}.csv")
    _atomic_write(out_dir / "identity_on_grid.json", json.dumps(ah.to_jsonable(rows), indent=1))
    L = ["", "## Identity with compatible grids (V_T on T's grid, K d on d's grid)", "",
         "| k | pair | parent a | parent b | ΔE₍b₎−ΔE₍a₎ main | tight | change | threshold | resolved |", "|---|---|---|---|---|---|---|---|---|"]
    for p in pairs:
        L.append(f"| {p['k']} | {p['pair']} | {tuple(p['parent_a'])} | {tuple(p['parent_b'])} | {p['dE_id_main']:.3g} | {p['dE_id_tight']:.3g} | "
                 f"{p['change']:.2g} | {p['threshold']:.2g} | {verdict(p['resolved'])} |")
    L += ["", "| k | alternative | parent | lin main | quad main | lin tight | quad tight |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['k']} | {r['alternative']} | {tuple(r['parent'])} | {r['lin_grid_main']:.3g} | {r['quad_grid_main']:.3g} | "
                 f"{r['lin_grid_tight']:.3g} | {r['quad_grid_tight']:.3g} |")
    md = out_dir / "divergence.md"
    txt = md.read_text().split("\n## Identity with compatible grids")[0]
    _atomic_write(md, txt.rstrip("\n") + "\n" + "\n".join(L) + "\n")
    return rows, pairs


def paired(rows_state, a="eta0", b="eta1", have_tight=True):
    ra = next(r for r in rows_state if r["alternative"] == a)
    rb = next(r for r in rows_state if r["alternative"] == b)
    res = {"k": ra["k"], "pair": f"{b}-{a}", "parent_a": ra["parent"], "parent_b": rb["parent"]}
    for q, src in (("dE", "dE_mT"), ("dE_identity", "dE_identity")):
        res[q + "_main"] = rb[src + "_main"] - ra[src + "_main"]
        if have_tight:
            res[q + "_tight"] = rb[src + "_tight"] - ra[src + "_tight"]
            res[q + "_change"] = res[q + "_tight"] - res[q + "_main"]
    res["roundoff_E"] = math.hypot(ra["roundoff_E_main"], rb["roundoff_E_main"])
    res["roundoff_id"] = math.hypot(ra["roundoff_id_main"], rb["roundoff_id_main"])
    # potential: distance between the two alternatives' potentials, via the common state
    res["dV_a_main"], res["dV_b_main"] = ra["dV_mT_main"], rb["dV_mT_main"]
    if have_tight:
        res["dV_a_tight"], res["dV_b_tight"] = ra["dV_mT_tight"], rb["dV_mT_tight"]
    res["drho_a"], res["drho_b"] = ra["drho_norm"], rb["drho_norm"]
    res["dof_equal"] = ra["dof_removed"] == rb["dof_removed"]
    return res


def resolved(value, change, roundoff, factor=3.0):
    """Combined criterion |value| > factor * max(|change on tightening|, roundoff).

    Without the second Poisson precision (change is None) the combined criterion is not
    evaluated: returns (None, None). ``exceeds_roundoff`` gives the roundoff-only flag.
    """
    if change is None:
        return None, None
    thr = factor * max(abs(change), roundoff)
    return bool(abs(value) > thr), thr


def exceeds_roundoff(value, roundoff, factor=3.0):
    return bool(abs(value) > factor * roundoff)


def verdict(flag):
    return "not evaluated" if flag is None else ("yes" if flag else "no")


# --------------------------------------------------------------------------
def gaussian_reference(name, mode="full", overrides=None):
    """Same diagnostics on a two-Gaussian density (phase-3 decision on G0)."""
    from vampyr import amdi_gaussians as gs

    cfg = dict(gs.PRESETS[mode])
    cfg.update(overrides or {})
    ref, val = gs.prepare_geometry(name, cfg)
    ref["E_ref"] = ref["E_unp"]  # paired deltas are relative to the same unpruned input
    ref["cfg"] = {"eps_poisson": cfg["eps_poisson"]}
    return ref, {"gaussian": name, "validation": val, "config": cfg, "ok": bool(val["charge_ok"])}


def run(ref_dir, out_dir, eps_tight_factor=0.1, quartiles=(0.25, 0.5, 0.75), n_first=3, tight=True, gaussian=None, group=None):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    meta = {"command": " ".join(sys.argv), "environment": ah.environment_metadata(), "ref_dir": str(ref_dir)}
    group = group or symmetry_group_for(gaussian)  # explicit per run: no state carried between calls
    if gaussian:
        ref, check = gaussian_reference(gaussian)
        meta["reference_check"] = check
        archived = None
    else:
        ref, check = load_reference(ref_dir)
        meta["reference_check"] = check
        log(f"reference check ok={check['ok']}: N0-2={check['N0'] - 2:+.2e}  E_ref={check['E_ref']:.12f} "
            f"(archived diff {check['E_ref_diff']:+.1e})  nodes={check['counts']['n_nodes']}")
        archived = json.loads((Path(ref_dir) / "paths.json").read_text())["normonly"]
    if not check["ok"]:
        raise RuntimeError("reference density check failed")
    meta["symmetry_group"] = group
    meta["symmetry_note"] = ("group of the unpruned input density and box; 'input-symmetry-equivalent sites' compares "
                             "coordinates only and does not test the invariance of the current state")
    meta["order_independence"] = order_independence_check(ref["mra"])
    log(f"order-independence check: {meta['order_independence']}")

    t0 = time.perf_counter()
    states = walk_states(ref["rho0"], archived_path=archived)
    meta["walk_time_s"] = time.perf_counter() - t0
    n_path = len(states)
    path0 = [{"parent": s["c0"]} for s in states]
    meta["n_path_eta0"] = n_path
    meta["walk_matches_archived_eta0_path"] = None if archived is None else (all(s.get("matches_archived", True) for s in states) and n_path == len(archived))
    dis = [s["k"] for s in states if not s["agree"]]
    meta["n_disagreements"] = len(dis)
    # disagreement-free intervals
    intervals = []
    run_start = None
    for s in states:
        if s["agree"] and run_start is None:
            run_start = s["k"]
        if not s["agree"] and run_start is not None:
            intervals.append([run_start, s["k"] - 1])
            run_start = None
    if run_start is not None:
        intervals.append([run_start, n_path - 1])
    meta["agreement_intervals"] = intervals
    for s in states:
        s["class"] = classify_choice(s, group)
    log(f"walk: {n_path} states, {len(dis)} disagreements, matches archived eta=0 path: {meta['walk_matches_archived_eta0_path']}")

    # selection of the measured disagreements
    sel = [(k, "first") for k in dis[:n_first]]
    for q in quartiles:
        kq = next((k for k in dis if k >= q * n_path), None)
        if kq is not None and kq not in [x[0] for x in sel]:
            sel.append((kq, f"first after {int(100 * q)}%"))
    meta["selected_states"] = sel

    P_main = ref["P"]
    eps_t = ref["cfg"]["eps_poisson"] * eps_tight_factor
    P_tight = vp.PoissonOperator(ref["mra"], eps_t) if tight else None
    meta["eps_main"], meta["eps_tight"] = ref["cfg"]["eps_poisson"], eps_t

    # candidate lists are fixed and saved before any energy is computed
    plan = []
    for k, why in sel:
        s = states[k]
        cands = {}  # parent key -> labels (duplicates of the same family keep every label)
        for key, tag in ((s["c0"], "eta0"), (s["c1"], "eta1")):
            cands.setdefault(tuple(key), []).append(tag)
        if k == dis[0]:
            # quartiles of the eta=0 ranking at the first divergent state (included even if the two minima coincide)
            r0 = s["ranking0"]
            n = len(r0)
            for q in (0.25, 0.5, 0.75, 1.0):
                j = min(n - 1, int(round(q * (n - 1))))
                cands.setdefault(tuple(r0[j][0]), []).append(f"q{int(100 * q)}_rank{j}")
        plan.append({"k": k, "why": why, "class": s["class"], "n_ranked": len(s["ranking0"]),
                     "candidates": [{"parent": list(key), "labels": tags, "alternative": tags[0]} for key, tags in cands.items()]})
    (out_dir / "candidates_frozen.json").write_text(json.dumps(ah.to_jsonable(plan), indent=1))
    log(f"frozen candidate list written ({sum(len(p['candidates']) for p in plan)} candidates in {len(plan)} states)")

    rows, pairs = [], []
    for pl in plan:
        k, why = pl["k"], pl["why"]
        s = states[k]
        alts = [tuple(c["parent"]) for c in pl["candidates"]]
        tags = [c["alternative"] for c in pl["candidates"]]
        log(f"== state k={k} ({why}): eta0 -> {s['c0']}, eta1 -> {s['c1']}  [{s['class']}]")
        rs = measure_state(ref, path0, k, alts, P_main, P_tight, tags)
        for r, c in zip(rs, pl["candidates"]):
            r["why"] = why
            r["labels"] = "+".join(c["labels"])
            r["choice_class"] = s["class"]
            r["p2"] = next((x[1] for x in s["ranking0"] if tuple(x[0]) == tuple(r["parent"])), None)
            r["d2"] = next((x[2] for x in s["ranking0"] if tuple(x[0]) == tuple(r["parent"])), None)
        rows += rs
        # every distinct pair of candidates from this state: D_ij = E_i - E_j (one solve per candidate and precision)
        for ia in range(len(rs)):
            for ib in range(ia + 1, len(rs)):
                a, b = rs[ia]["alternative"], rs[ib]["alternative"]
                pr = paired(rs, a=a, b=b, have_tight=tight)
                main_pair = {a, b} == {"eta0", "eta1"}
                pr["why"] = why if main_pair else ("quartile candidate (phase-3 test)" if k == dis[0] else why)
                pr["class"] = s["class"] if main_pair else "same list, distinct candidate"
                pr["labels_a"], pr["labels_b"] = rs[ia]["labels"], rs[ib]["labels"]
                if main_pair:
                    pr["pref0_rel"], pr["pref1_rel"] = s["pref0_rel"], s["pref1_rel"]
                    pr["margin0_runnerup"], pr["margin1_runnerup"] = s["margin0_runnerup"], s["margin1_runnerup"]
                pr["symmetric_input"] = tuple(rs[ib]["parent"]) in symmetry_images(tuple(rs[ia]["parent"]), group)
                pr["charge_ok_both"] = bool(rs[ia]["charge_ok"] and rs[ib]["charge_ok"])
                pr["dE_resolved"], pr["dE_threshold"] = resolved(pr["dE_main"], pr.get("dE_change"), pr["roundoff_E"])
                pr["dEid_resolved"], pr["dEid_threshold"] = resolved(pr["dE_identity_main"], pr.get("dE_identity_change"), pr["roundoff_id"])
                pr["dE_exceeds_roundoff"] = exceeds_roundoff(pr["dE_main"], pr["roundoff_E"])
                pairs.append(pr)
        _write(out_dir, meta, states, rows, pairs, n_path)

    meta["wall_time_s"] = time.perf_counter() - t_start
    _write(out_dir, meta, states, rows, pairs, n_path)
    log(f"done in {meta['wall_time_s']:.0f}s -> {out_dir}")
    return meta


ALT_FIELDS = [
    "k", "why", "choice_class", "alternative", "labels", "parent_level", "parent_translation", "p2", "d2", "T_nodes", "rho_m_nodes",
    "dof_T", "dof_m", "dof_removed", "N_m_minus_2", "charge_ok", "drho_norm", "drho_norm_from_norms",
    "E_T_main", "E_m_main", "dE_mT_main", "dE_mref_main", "lin_main", "quad_main", "dE_identity_main",
    "dV_mT_main", "V_m_err_vs_ref_main", "V_T_nodes_main", "V_m_nodes_main", "roundoff_E_main", "roundoff_id_main", "roundoff_V_main",
    "E_T_tight", "E_m_tight", "dE_mT_tight", "dE_mref_tight", "lin_tight", "quad_tight", "dE_identity_tight",
    "dV_mT_tight", "V_m_nodes_tight", "t_main", "t_tight",
]


def _write(out_dir, meta, states, rows, pairs, n_path):
    slim = [{k: v for k, v in s.items() if k not in ("ranking0",)} for s in states]
    (out_dir / "states.json").write_text(json.dumps(ah.to_jsonable(slim)))
    first = [s for s in states if "ranking0" in s][:12]
    (out_dir / "rankings_at_disagreements.json").write_text(json.dumps(ah.to_jsonable(first)))
    ah.write_csv(out_dir / "alternatives.csv", rows, ALT_FIELDS)
    (out_dir / "alternatives.json").write_text(json.dumps(ah.to_jsonable(rows), indent=1))
    pf = sorted({k for p in pairs for k in p})
    ah.write_csv(out_dir / "paired_deltas.csv", pairs, ["k", "pair", "why", "class"] + [k for k in pf if k not in ("k", "pair", "why", "class")])
    (out_dir / "metadata.json").write_text(json.dumps(ah.to_jsonable(ah.public_paths(meta)), indent=1))
    write_markdown(out_dir, meta, rows, pairs, n_path)


def g3(x):
    return "—" if x is None else f"{x:.3g}"


def write_markdown(out_dir, meta, rows, pairs, n_path):
    g = (meta.get("reference_check") or {}).get("gaussian")
    L = [f"# First divergent collapse choices ({'two Gaussians ' + g if g else 'frozen helium'})", ""]
    L.append(f"eta=0 path: {n_path} collapses, {meta.get('n_disagreements')} states where eta=0 and eta=1 choose differently. "
             f"Poisson main eps {meta.get('eps_main')}, tight eps {meta.get('eps_tight')}.")
    L.append("")
    L.append("| k | why | class | eta0 parent | eta1 parent | p2 eta0 | p2 eta1 | ΔE eta0 (main) | ΔE eta1 (main) | ΔE₁−ΔE₀ main | tight | change | threshold | resolved | > 3·roundoff | identity ΔE₁−ΔE₀ | \\|ΔV\\| eta0 | \\|ΔV\\| eta1 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for p in pairs:
        if p["pair"] != "eta1-eta0":
            continue
        ra = next(r for r in rows if r["k"] == p["k"] and r["alternative"] == "eta0")
        rb = next(r for r in rows if r["k"] == p["k"] and r["alternative"] == "eta1")
        L.append(f"| {p['k']} | {p['why']} | {p['class']} | {tuple(p['parent_a'])} | {tuple(p['parent_b'])} | {g3(ra['p2'])} | {g3(rb['p2'])} | "
                 f"{g3(ra['dE_mT_main'])} | {g3(rb['dE_mT_main'])} | {g3(p['dE_main'])} | {g3(p.get('dE_tight'))} | {g3(p.get('dE_change'))} | "
                 f"{g3(p['dE_threshold'])} | {verdict(p['dE_resolved'])} | {verdict(p.get('dE_exceeds_roundoff'))} | {g3(p['dE_identity_main'])} | {g3(ra['dV_mT_main'])} | {g3(rb['dV_mT_main'])} |")
    q = [p for p in pairs if p["pair"] != "eta1-eta0"]
    if q:
        L += ["", "Other pairs of distinct, equal-cost candidates from the same state (the quartiles of the eta=0 ranking at the first divergent state were fixed before computing energies):", "",
              "| k | pair | labels a | labels b | parent a | parent b | ΔE_b−ΔE_a main | tight | change | threshold | resolved | > 3·roundoff |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for p in q:
            L.append(f"| {p['k']} | {p['pair']} | {p.get('labels_a', '')} | {p.get('labels_b', '')} | {tuple(p['parent_a'])} | {tuple(p['parent_b'])} | {g3(p['dE_main'])} | {g3(p.get('dE_tight'))} | "
                     f"{g3(p.get('dE_change'))} | {g3(p['dE_threshold'])} | {verdict(p['dE_resolved'])} | {verdict(p.get('dE_exceeds_roundoff'))} |")
    L += ["", "Criterion: a paired difference is resolved only if \\|Δ\\| > 3·max(\\|change on tightening Poisson\\|, roundoff estimate ε·\\|E\\|·√n); "
          "'not evaluated' when the tight precision was not run. The column '> 3·roundoff' is the roundoff-only flag, "
          "not a resolution test. Symmetry: group of the unpruned input (coordinates only).", ""]
    (out_dir / "divergence.md").write_text("\n".join(L).rstrip() + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", default="benchmarks/amdi_helium/results/full", help="archived full run (rho0.tree, metadata.json, paths.json)")
    ap.add_argument("--out", default="benchmarks/amdi_helium/results/divergence")
    ap.add_argument("--eps-tight-factor", type=float, default=0.1)
    ap.add_argument("--n-first", type=int, default=3)
    ap.add_argument("--no-tight", action="store_true")
    ap.add_argument("--identity-pass", action="store_true", help="only add the identity measured on compatible grids to an existing --out")
    ap.add_argument("--states", default=None, help="comma-separated states for --identity-pass (default: all measured)")
    ap.add_argument("--gaussian", default=None, help="run on a two-Gaussian geometry (e.g. G0) instead of the archived helium density")
    ap.add_argument("--symmetry", choices=["Oh", "C4v_x", "none"], default=None,
                    help="point group of the input (default: Oh for helium, C4v_x for Gaussians on x, none otherwise)")
    ap.add_argument("--overwrite", action="store_true", help="allow a first pass into a directory that already holds one")
    a = ap.parse_args(argv)
    if a.identity_pass:
        st = None if a.states is None else [int(x) for x in a.states.split(",")]
        run_identity_pass(a.ref, a.out, gaussian=a.gaussian, eps_tight_factor=a.eps_tight_factor, only_states=st)
        return
    if (Path(a.out) / "alternatives.json").exists() and not a.overwrite:
        ap.error(f"{a.out} already holds a first pass; choose a new --out (or --overwrite)")
    run(a.ref, a.out, eps_tight_factor=a.eps_tight_factor, n_first=a.n_first, tight=not a.no_tight, gaussian=a.gaussian,
        group=a.symmetry)


if __name__ == "__main__":
    main()
