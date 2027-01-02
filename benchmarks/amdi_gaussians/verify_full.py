#!/usr/bin/env python3
# usage: python benchmarks/amdi_gaussians/verify_full.py benchmarks/amdi_gaussians/results/full benchmarks/amdi_gaussians/results/full/verification
"""Independent re-derivation of the two-Gaussian tables from the full-run CSVs (no recomputation of trees).

Checks, in both directions, that every level / budget / selected configuration expected from raw_sweep.csv
is present exactly once in same_size.csv, budgets.csv and final_timing.csv, with the same keys
(geometry, method, independent coefficients, nodes) and values. Writes verification.json (with the list
of problems) and same_size_rebuilt.csv; exits with status 1 if any problem is found, 0 otherwise.
"""
import csv, json, math, sys, statistics
from pathlib import Path
D = Path(sys.argv[1]); OUT = Path(sys.argv[2])
G = ["G0", "G1", "G2", "G3"]
E_EX = {"G0": 1.5503061331807837, "G1": 1.5503061331807837, "G2": 1.329938742365447, "G3": 1.329938742365447}
num = lambda x: float(x) if x not in ("", None) else None
res = {"geometries": {}, "problems": []}
problems = res["problems"]


def problem(g, what, detail=None):
    problems.append({"geometry": g, "check": what, "detail": detail})
lines = []
same_rows_all = []
for g in G:
    meta = json.loads((D / g / "metadata.json").read_text())
    conv = meta["convergence"]; val = meta["validation"]
    raw = list(csv.DictReader(open(D / g / "raw_sweep.csv")))
    for r in raw:
        for k in ("param", "n_nodes", "n_independent_coefs", "V_rms_seg", "abs_err", "E", "dE_prune", "N_minus_N0", "t_total_median", "t_total_min", "t_total_max"):
            r[k] = num(r[k])
        r["charge_ok"] = r["charge_ok"] == "True"
    keys = [(r["method"], r["param"]) for r in raw]
    for k in {k for k in keys if keys.count(k) > 1}:
        problem(g, "raw_sweep: duplicate (method, param)", k)
    ctrls = [r for r in raw if r["phase"] == "control"]
    if len(ctrls) != 1:
        problem(g, "raw_sweep: expected one control row", len(ctrls))
    ctrl = ctrls[0]
    if val["E_ex"] != E_EX[g]:
        problem(g, "analytic E_ex differs from reference", (val["E_ex"], E_EX[g]))
    if ctrl["E"] != val["E_unpruned"] or ctrl["n_nodes"] != val["rho0_counts"]["n_nodes"]:
        problem(g, "control row differs from metadata validation", (ctrl["E"], val["E_unpruned"]))
    if not all(r["charge_ok"] for r in raw):
        problem(g, "charge check failed in raw_sweep")
    n0 = ctrl["n_nodes"]
    thrV = 3 * conv["Vrms_floor_pruning"]
    thrE = 3 * conv["E_floor_pruning"]
    gi = {"E_ex_metadata": val["E_ex"], "E_ex_reference": E_EX[g], "E_ex_match": val["E_ex"] == E_EX[g],
          "N0_minus_2": val["N0_minus_2"], "E_unp_minus_ex": val["E_unpruned_minus_ex"], "E_from_csv_minus_ex": ctrl["E"] - E_EX[g],
          "n0": n0, "Vrms_floor_pruning": conv["Vrms_floor_pruning"], "thr_V": thrV, "E_floor_pruning": conv["E_floor_pruning"],
          "E_floor_total": conv["E_floor_total"], "thr_E": thrE, "supported_budgets": conv["supported_budgets"],
          "all_charge_ok": all(r["charge_ok"] for r in raw), "max_abs_N_minus_N0": max(abs(r["N_minus_N0"]) for r in raw)}
    # equal-size levels rebuilt from raw_sweep: every node count reached by native crop
    nat = {}
    for r in raw:
        if r["method"] == "native":
            nat.setdefault(int(r["n_nodes"]), r)  # first row reaching the count (same as run_geometry's next())
    levels = []
    for n, rn in sorted(nat.items(), reverse=True):
        if (n0 - n) % 8:
            continue
        k = (n0 - n) // 8
        ra = [r for r in raw if r["method"] == "amdi" and r["param"] == k]
        rz = [r for r in raw if r["method"] == "normonly" and r["param"] == k]
        if not ra or not rz:
            continue
        ra, rz = ra[0], rz[0]
        keys_ok = ra["n_independent_coefs"] == rn["n_independent_coefs"] == rz["n_independent_coefs"] and ra["n_nodes"] == rz["n_nodes"] == n
        L = {"geometry": g, "n_nodes": n, "merges": k, "n_independent_coefs": int(rn["n_independent_coefs"]), "keys_ok": keys_ok,
             "native_param": rn["param"], "native_rms": rn["V_rms_seg"], "eta1_rms": ra["V_rms_seg"], "eta0_rms": rz["V_rms_seg"],
             "native_abs_err": rn["abs_err"], "eta1_abs_err": ra["abs_err"], "eta0_abs_err": rz["abs_err"],
             "native_hash": rn["topology_hash"], "eta1_hash": ra["topology_hash"], "eta0_hash": rz["topology_hash"]}
        L["cells_eta1_eq_native"] = L["eta1_hash"] == L["native_hash"]
        L["cells_eta1_eq_eta0"] = L["eta1_hash"] == L["eta0_hash"]
        L["rms_eta1_eq_eta0_exact"] = L["eta1_rms"] == L["eta0_rms"]
        L["abs_err_eta1_eq_eta0_exact"] = L["eta1_abs_err"] == L["eta0_abs_err"]
        L["d_rms_native_minus_eta1"] = L["native_rms"] - L["eta1_rms"]
        L["d_rms_native_minus_eta0"] = L["native_rms"] - L["eta0_rms"]
        L["d_rms_eta1_minus_eta0"] = L["eta1_rms"] - L["eta0_rms"]
        L["d_E_eta1_minus_eta0"] = abs(L["eta1_abs_err"] - L["eta0_abs_err"])
        L["thr_V"], L["thr_E"] = thrV, thrE
        def cls(d, thr):
            return "collapse better" if d > thr else ("native better" if -d > thr else "below threshold")
        L["class_eta1_vs_native"] = cls(L["d_rms_native_minus_eta1"], thrV)
        L["class_eta0_vs_native"] = cls(L["d_rms_native_minus_eta0"], thrV)
        L["eta1_vs_eta0_rms_resolved"] = abs(L["d_rms_eta1_minus_eta0"]) > thrV
        L["eta1_vs_eta0_E_resolved"] = L["d_E_eta1_minus_eta0"] > thrE
        L["ratio_eta1_over_native"] = L["eta1_rms"] / L["native_rms"]
        L["trivial"] = n in (n0,) or k == meta["path_length"]
        levels.append(L)
    same_rows_all += levels
    # compare with same_size.csv
    ss = list(csv.DictReader(open(D / g / "same_size.csv")))
    ss_n = [int(r["n_nodes"]) for r in ss]
    for n in {n for n in ss_n if ss_n.count(n) > 1}:
        problem(g, "same_size.csv: duplicate level", n)
    for n in sorted({L["n_nodes"] for L in levels} - set(ss_n)):
        problem(g, "same_size.csv: expected level missing", n)
    for n in sorted(set(ss_n) - {L["n_nodes"] for L in levels}):
        problem(g, "same_size.csv: unexpected level", n)
    if meta.get("same_size_targets"):
        exp = sorted(int(n) for n in meta["same_size_targets"]["reachable"])
        if exp != sorted(L["n_nodes"] for L in levels):
            problem(g, "levels rebuilt from raw_sweep differ from metadata same_size_targets", (exp, sorted(L["n_nodes"] for L in levels)))
    for L in levels:
        if not L["keys_ok"]:
            problem(g, "level keys differ between methods (nodes / independent coefficients)", L["n_nodes"])
    mism = []
    for r in ss:
        L = next((x for x in levels if x["n_nodes"] == int(r["n_nodes"])), None)
        if L is None:
            mism.append(("missing level", r["n_nodes"])); continue
        for a_, b_ in (("n_independent_coefs", "n_independent_coefs"), ("merges", "merges")):
            if int(float(r[a_])) != int(L[b_]):
                mism.append((r["n_nodes"], a_, r[a_], L[b_]))
        for a, b in (("native_V_rms_seg", "native_rms"), ("amdi_V_rms_seg", "eta1_rms"), ("normonly_V_rms_seg", "eta0_rms"),
                     ("native_abs_err", "native_abs_err"), ("amdi_abs_err", "eta1_abs_err"), ("normonly_abs_err", "eta0_abs_err")):
            if float(r[a]) != L[b]:
                mism.append((r["n_nodes"], a, r[a], L[b]))
        if (r["amdi_same_cells_as_native"] == "True") != L["cells_eta1_eq_native"]:
            mism.append((r["n_nodes"], "cells eta1/native", r["amdi_same_cells_as_native"], L["cells_eta1_eq_native"]))
        if (int(r["amdi_vs_normonly_symdiff"]) == 0) != L["cells_eta1_eq_eta0"]:
            mism.append((r["n_nodes"], "cells eta1/eta0", r["amdi_vs_normonly_symdiff"], L["cells_eta1_eq_eta0"]))
    gi["same_size_csv_levels"] = len(ss); gi["rebuilt_levels"] = len(levels); gi["same_size_mismatches"] = mism
    for m_ in mism:
        problem(g, "same_size.csv value differs from raw_sweep", m_)
    gi["levels_trivial"] = [L["n_nodes"] for L in levels if L["trivial"]]
    gi["all_keys_ok"] = all(L["keys_ok"] for L in levels)
    for arm in ("eta1", "eta0"):
        gi[f"{arm}_vs_native"] = {c: sum(1 for L in levels if L[f"class_{arm}_vs_native"] == c) for c in ("collapse better", "native better", "below threshold")}
    gi["cells_eta1_ne_native"] = sum(1 for L in levels if not L["cells_eta1_eq_native"])
    gi["cells_eta1_ne_eta0"] = [L["n_nodes"] for L in levels if not L["cells_eta1_eq_eta0"]]
    gi["rms_eta1_ne_eta0_exact"] = [(L["n_nodes"], L["d_rms_eta1_minus_eta0"]) for L in levels if not L["rms_eta1_eq_eta0_exact"]]
    gi["E_eta1_ne_eta0_exact"] = [(L["n_nodes"], L["d_E_eta1_minus_eta0"]) for L in levels if not L["abs_err_eta1_eq_eta0_exact"]]
    gi["eta1_vs_eta0_rms_resolved"] = sum(L["eta1_vs_eta0_rms_resolved"] for L in levels)
    gi["eta1_vs_eta0_E_resolved"] = sum(L["eta1_vs_eta0_E_resolved"] for L in levels)
    best = min(levels, key=lambda L: L["ratio_eta1_over_native"])
    gi["best_ratio"] = (best["ratio_eta1_over_native"], best["n_nodes"])
    gi["better_levels"] = [(L["n_nodes"], L["native_rms"], L["eta1_rms"], L["ratio_eta1_over_native"]) for L in levels if L["class_eta1_vs_native"] == "collapse better"]
    # budgets: recompute fastest-valid (sweep timing) and matched pairs from raw_sweep; timings from final_timing.csv
    ft = list(csv.DictReader(open(D / g / "final_timing.csv")))
    ftl = {(r["method"], float(r["param"])): r for r in ft}
    bud = list(csv.DictReader(open(D / g / "budgets.csv")))
    ftk = [(r["method"], float(r["param"])) for r in ft]
    for k in {k for k in ftk if ftk.count(k) > 1}:
        problem(g, "final_timing.csv: duplicate configuration", k)
    bl = [float(r["budget"]) for r in bud]
    if sorted(bl) != sorted(conv["supported_budgets"]) or len(set(bl)) != len(bl):
        problem(g, "budgets.csv rows differ from supported budgets", (bl, conv["supported_budgets"]))
    gi["budgets"] = []
    for br in bud:
        b = float(br["budget"])
        o = {"budget": b}
        for m in ("native", "amdi", "normonly"):
            q = [r for r in raw if r["method"] == m and r["abs_err"] <= b and r["charge_ok"]]
            best = min(q, key=lambda r: r["t_total_median"])
            if (m, best["param"]) not in ftl:
                problem(g, "selected configuration not re-timed in final_timing.csv", (b, m, best["param"]))
                continue
            f = ftl[(m, best["param"])]
            if float(br[f"{m}_param"]) != best["param"]:
                problem(g, "budgets.csv selection differs from the recomputed one", (b, m, br[f"{m}_param"], best["param"]))
            if float(br[f"{m}_abs_err"]) != best["abs_err"] or float(br[f"{m}_t"]) != float(f["t_total_median"]):
                problem(g, "budgets.csv value differs from raw_sweep / final_timing", (b, m))
            o[m] = {"param": best["param"], "abs_err": best["abs_err"], "n_nodes": best["n_nodes"], "csv_param_match": float(br[f"{m}_param"]) == best["param"],
                    "t_med": float(f["t_total_median"]), "t_min": float(f["t_total_min"]), "t_max": float(f["t_total_max"]),
                    "n_qualifying": len(q), "abs_err_over_budget": best["abs_err"] / b}
        if not all(m in o for m in ("native", "amdi", "normonly")):
            gi["budgets"].append(o)
            continue
        o["ratio_nat_over_eta1"] = o["native"]["t_med"] / o["amdi"]["t_med"]
        o["ranges_overlap_nat_eta1"] = not (o["native"]["t_max"] < o["amdi"]["t_min"] or o["amdi"]["t_max"] < o["native"]["t_min"])
        o["equal_error"] = max(o["native"]["abs_err"], o["amdi"]["abs_err"]) / min(o["native"]["abs_err"], o["amdi"]["abs_err"]) <= 1.10
        for m in ("amdi", "normonly"):
            floor = conv["E_floor_total"]; bestp = None
            for n_ in [r for r in raw if r["method"] == "native"]:
                for a in [r for r in raw if r["method"] == m]:
                    en, ea = n_["abs_err"], a["abs_err"]
                    if en > b or ea > b or min(en, ea) <= floor or not (n_["charge_ok"] and a["charge_ok"]):
                        continue
                    ratio = max(en, ea) / min(en, ea)
                    if ratio <= 1.10:
                        key = (-min(en, ea), ratio)
                        if bestp is None or key < bestp[0]:
                            bestp = (key, n_, a, ratio)
            if bestp:
                _, n_, a, ratio = bestp
                if ("native", n_["param"]) not in ftl or (m, a["param"]) not in ftl:
                    problem(g, "matched pair not re-timed", (b, m))
                    o[f"match_{m}"] = None
                    continue
                fn, fa = ftl[("native", n_["param"])], ftl[(m, a["param"])]
                o[f"match_{m}"] = {"native_param": n_["param"], "param": a["param"], "errs": [n_["abs_err"], a["abs_err"]], "err_ratio": ratio,
                                   "native_t": [float(fn["t_total_min"]), float(fn["t_total_median"]), float(fn["t_total_max"])],
                                   "arm_t": [float(fa["t_total_min"]), float(fa["t_total_median"]), float(fa["t_total_max"])],
                                   "speed_native_over": float(fn["t_total_median"]) / float(fa["t_total_median"]),
                                   "csv_speed": num(br.get(f"match_{m}_speed_native_over")),
                                   "csv_params_match": num(br.get(f"match_{m}_param")) == a["param"] and num(br.get(f"match_{m}_native_param")) == n_["param"]}
                if not o[f"match_{m}"]["csv_params_match"] or o[f"match_{m}"]["csv_speed"] != o[f"match_{m}"]["speed_native_over"]:
                    problem(g, "budgets.csv matched pair differs from the recomputed one", (b, m))
                fnr = o[f"match_{m}"]
                fnr["ranges_overlap"] = not (fnr["native_t"][2] < fnr["arm_t"][0] or fnr["arm_t"][2] < fnr["native_t"][0])
            else:
                o[f"match_{m}"] = None
                if br.get(f"match_{m}_param"):
                    problem(g, "budgets.csv has a matched pair that is not recomputed", (b, m))
        gi["budgets"].append(o)
    # timing dispersion over all re-timed configurations
    gi["timing_rel_spread"] = sorted(((float(r["t_total_max"]) - float(r["t_total_min"])) / float(r["t_total_median"]) for r in ft))
    res["geometries"][g] = gi
# totals
res["totals"] = {"levels": len(same_rows_all), "collapse_better_eta1": sum(1 for L in same_rows_all if L["class_eta1_vs_native"] == "collapse better"),
                 "native_better_eta1": sum(1 for L in same_rows_all if L["class_eta1_vs_native"] == "native better"),
                 "nontrivial_levels": sum(1 for L in same_rows_all if not L["trivial"])}
g3 = next((L for L in same_rows_all if L["geometry"] == "G3" and L["n_nodes"] == 224), None)
if g3 is not None:
    res["G3_224"] = {k: g3[k] for k in ("native_rms", "eta1_rms", "eta0_rms", "native_abs_err", "eta1_abs_err", "eta0_abs_err", "ratio_eta1_over_native", "n_independent_coefs", "merges", "native_param")}
    res["G3_224"]["abs_err_ratio_native_over_eta1"] = g3["native_abs_err"] / g3["eta1_abs_err"]
    res["G3_224"]["rms_ratio_native_over_eta1"] = g3["native_rms"] / g3["eta1_rms"]
res["ok"] = not problems
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "verification.json").write_text(json.dumps(res, indent=1, default=str))
keys = list(same_rows_all[0].keys())
with open(OUT / "same_size_rebuilt.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); [w.writerow(L) for L in same_rows_all]
if problems:
    print(f"verification FAILED: {len(problems)} problem(s), see {OUT / 'verification.json'}", file=sys.stderr)
    for p_ in problems:
        print(f"  {p_['geometry']}: {p_['check']}: {p_['detail']}", file=sys.stderr)
    sys.exit(1)
print(f"verification ok: {res['totals']['levels']} levels, {res['totals']['collapse_better_eta1']} resolved in favour of the collapse; "
      f"report in {OUT / 'verification.json'}")
