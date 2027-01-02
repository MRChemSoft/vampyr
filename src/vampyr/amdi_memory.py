"""Measured peak memory of the selected benchmark configurations (out of process).

Each measurement runs in a fresh Python process that loads the frozen density
saved by ``vampyr.amdi_helium`` (``<out>/rho0.tree``) and builds the common
Poisson operator. Its peak resident set size (``ru_maxrss``) is recorded

  * after setup (baseline: interpreter, module, rho0, operator),
  * after building the candidate (fresh copy + graph + pruning),
  * after the Poisson application and energy contraction.

The reported increments are measured peaks above the baseline, not storage
estimates. ``ru_maxrss`` is monotone and page-granular, and MRCPP allocates
nodes in chunks, so small differences are not resolved.

Usage::

    python -m vampyr.amdi_memory --out benchmarks/amdi_helium/results/full [--repeats 3]
"""

import argparse
import json
import os
import resource
import statistics
import subprocess
import sys
from pathlib import Path

from vampyr.amdi_citation import notify_amdi_use


def maxrss_bytes():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r if sys.platform == "darwin" else r * 1024  # macOS: bytes, Linux: KiB


def worker(outdir, method, param):
    import gc

    import numpy as np

    from vampyr import vampyr3d as vp
    from vampyr import amdi_helium as ah

    outdir = Path(outdir)
    meta = json.loads((outdir / "metadata.json").read_text())
    cfg = meta["config"]
    mra = vp.MultiResolutionAnalysis(order=cfg["order"], box=[-cfg["box"], cfg["box"]])
    rho0 = vp.FunctionTree(mra)
    rho0.loadTree(str(outdir / "rho0"))
    P = vp.PoissonOperator(mra, cfg["eps_poisson"])
    gc.collect()
    rss0 = maxrss_bytes()
    if method == "native":
        cand, _ = ah.native_candidate(rho0, float(param))
    else:
        cand, _ = ah.amdi_candidate(rho0, 1.0 if method == "amdi" else 0.0, int(param))
    rss1 = maxrss_bytes()
    V, E = ah.hartree(P, cand)
    rss2 = maxrss_bytes()
    st = vp.amdi.storage(cand)
    out = {
        "method": method, "param": param, "E": E, "dE": E - meta["reference"]["E_ref"],
        "rss_baseline": rss0, "rss_after_candidate": rss1, "rss_after_poisson": rss2,
        "peak_increment_candidate": rss1 - rss0, "peak_increment_total": rss2 - rss0,
        "cand_nodes": cand.nNodes(), "V_nodes": V.nNodes(),
        "cand_chunk_bytes": st["n_chunks"] * (st["coef_chunk_bytes"] + st["node_chunk_bytes"]),
        "rho0_nodes": rho0.nNodes(),
    }
    print("RESULT " + json.dumps(out), flush=True)


def driver(outdir, repeats):
    outdir = Path(outdir)
    final = json.loads((outdir / "final_timing.json").read_text())
    configs = [(f["method"], f["param"], f.get("roles", [])) for f in final]
    rows = []
    for method, param, roles in configs:
        if method == "amdi":
            # workers run graph-guided AMDI with captured output: show the notice here, once, to the person
            # running the driver; the worker protocol (RESULT line on stdout) is unchanged
            notify_amdi_use()
        res = []
        for _ in range(repeats):
            p = subprocess.run([sys.executable, "-m", "vampyr.amdi_memory", "--worker", str(outdir), method, str(param)],
                               capture_output=True, text=True, env=os.environ.copy())
            line = next((l for l in p.stdout.splitlines() if l.startswith("RESULT ")), None)
            if line is None:
                raise RuntimeError(f"worker failed for {method} {param}:\n{p.stdout}\n{p.stderr}")
            res.append(json.loads(line[7:]))
        r = dict(res[0])
        r["roles"] = roles
        for k in ("peak_increment_candidate", "peak_increment_total", "rss_baseline"):
            v = [x[k] for x in res]
            r[k + "_median"] = statistics.median(v)
            r[k + "_min"] = min(v)
            r[k + "_max"] = max(v)
        r["repeats"] = repeats
        rows.append(r)
        print(f"{method:8s} {param!s:>10}  cand nodes {r['cand_nodes']:6d}  V nodes {r['V_nodes']:6d}  "
              f"peak +{r['peak_increment_candidate_median'] / 2**20:7.1f} MiB (candidate)  "
              f"+{r['peak_increment_total_median'] / 2**20:7.1f} MiB (total)  dE={r['dE']:+.2e}", flush=True)
    (outdir / "memory.json").write_text(json.dumps(rows, indent=1))
    lines = ["| method | param | roles | candidate nodes | V nodes | chunk storage of candidate (MiB, estimate) | "
             "measured peak increment: candidate (MiB) | measured peak increment: total incl. Poisson (MiB) |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['method']} | {r['param']} | {', '.join(r['roles'])} | {r['cand_nodes']} | {r['V_nodes']} | "
                     f"{r['cand_chunk_bytes'] / 2**20:.1f} | {r['peak_increment_candidate_median'] / 2**20:.1f} "
                     f"[{r['peak_increment_candidate_min'] / 2**20:.1f}, {r['peak_increment_candidate_max'] / 2**20:.1f}] | "
                     f"{r['peak_increment_total_median'] / 2**20:.1f} [{r['peak_increment_total_min'] / 2**20:.1f}, "
                     f"{r['peak_increment_total_max'] / 2**20:.1f}] |")
    (outdir / "memory.md").write_text("\n".join(lines) + "\n")
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join("benchmarks", "amdi_helium", "results", "full"))
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--worker", nargs=3, metavar=("OUT", "METHOD", "PARAM"))
    a = ap.parse_args(argv)
    if a.worker:
        worker(*a.worker)
    else:
        driver(a.out, a.repeats)


if __name__ == "__main__":
    main()
