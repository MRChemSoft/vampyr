"""Frozen-orbital helium benchmark: AMDI-guided pruning vs native VAMPyR crop.

Question: does AMDI-guided pruning of an already resolved helium density
reduce the cost of computing its Hartree energy at a given absolute error,
compared with the native ``FunctionTree.crop``?

Energy convention (atomic units), used for every reported energy::

    P   = vp.PoissonOperator(mra, eps_poisson)   # kernel 1/(4 pi r)
    v_h = P((4.0 * np.pi) * rho)
    e_h = 0.5 * vp.dot(rho, v_h)

with rho_0 = 2 |phi|^2 the total RHF density, so E_H[rho_0] = 2 J_11.

Run ``python -m vampyr.amdi_helium --help``.
"""

import argparse
import csv
import json
import math
import os
import platform
import random
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from vampyr import vampyr3d as vp
from vampyr import amdi_graph as ag

FOUR_PI = 4.0 * np.pi
Z_HE = 2.0


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------
def log(*args):
    print(*args, flush=True)


def hartree(P, rho):
    """(V_H[rho], E_H[rho]) with the benchmark convention."""
    v = P(FOUR_PI * rho)
    return v, 0.5 * vp.dot(rho, v)


def accurate_product(prec, a, b, c=1.0):
    """c*a*b adaptively refined to (relative) precision prec, starting from the union grid."""
    out = vp.FunctionTree(a.MRA())
    vp.advanced.build_grid(out=out, inp=a, max_iter=-1)
    vp.advanced.build_grid(out=out, inp=b, max_iter=-1)
    vp.advanced.multiply(prec, out, c, a, b, -1, False, False)
    return out


def diff_norm(f, g):
    """||f - g||_2 on the union grid (exact for nested trees; no truncation)."""
    return (f - g).norm()


def tree_counts(tree):
    t = vp.amdi.node_table(tree)
    flags = t["flags"]
    n_nodes = len(flags)
    n_roots = int(np.sum(flags & ag.FLAG_ROOT > 0))
    kp1_d = int(t["kp1_d"])
    return {
        "n_nodes": n_nodes,
        "n_leaves": int(np.sum((flags & ag.FLAG_END) > 0)),
        "n_roots": n_roots,
        "n_independent_coefs": kp1_d * (n_roots + 7 * n_nodes),
        "n_stored_coefs": kp1_d * 8 * n_nodes,
    }


def git_info(path):
    def run(*cmd):
        try:
            return subprocess.check_output(cmd, cwd=path, stderr=subprocess.DEVNULL, text=True).strip()
        except Exception:
            return None

    return {
        "path": str(path),
        "commit": run("git", "rev-parse", "HEAD"),
        "branch": run("git", "rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(run("git", "status", "--porcelain")),
        "describe": run("git", "describe", "--always", "--dirty"),
    }


def environment_metadata():
    import vampyr

    mod = Path(vampyr.__file__).resolve()
    so = [str(p.resolve()) for p in mod.parent.glob("_vampyr*.so")]
    # module dir is <checkout>/build/lib/pythonX.Y/site-packages/vampyr when run from the build tree
    checkout = None
    for parent in mod.parents:
        if (parent / ".git").exists() and (parent / "src" / "vampyr").exists():
            checkout = parent
            break
    src_link = Path(vampyr.__file__)
    checkout_from_src = None
    try:
        real_init = src_link.resolve()
        for parent in real_init.parents:
            if (parent / ".git").exists():
                checkout_from_src = parent
                break
    except Exception:
        pass
    co = checkout or checkout_from_src
    meta = {
        "python": sys.version,
        "executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "cpu_count": os.cpu_count(),
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "numpy": np.__version__,
        "vampyr_module": str(Path(vampyr.__file__)),
        "vampyr_extension": so,
        "vampyr_version": getattr(vampyr, "__version__", None),
        "mrcpp_version_reported": vampyr.mrcpp_version() if hasattr(vampyr, "mrcpp_version") else None,
    }
    try:
        import subprocess as sp

        meta["cpu_brand"] = sp.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    except Exception:
        pass
    if co is not None:
        meta["vampyr_git"] = git_info(co)
        mrcpp_src = co / "build" / "_deps" / "mrcpp-src"
        if mrcpp_src.exists():
            meta["mrcpp_source"] = "fetched pinned dependency (FetchContent, cmake/custom/fetch_mrcpp.cmake)"
            meta["mrcpp_git"] = git_info(mrcpp_src)
        else:
            meta["mrcpp_source"] = "system (find_package)"
        cache = co / "build" / "CMakeCache.txt"
        if cache.exists():
            for line in cache.read_text().splitlines():
                if line.startswith("MRCPP_DIR:") or line.startswith("CMAKE_BUILD_TYPE:") or line.startswith("CMAKE_CXX_COMPILER:"):
                    k, v = line.split("=", 1)
                    meta["cmake_" + k.split(":")[0]] = v
    return meta


# --------------------------------------------------------------------------
# 1. reference preparation (SCF runs only here)
# --------------------------------------------------------------------------
def f_nuc(r):
    R = np.sqrt(r[0] ** 2 + r[1] ** 2 + r[2] ** 2)
    return -Z_HE / R


def f_phi_guess(r):
    return np.exp(-(r[0] ** 2 + r[1] ** 2 + r[2] ** 2))


def laplace(D, f):
    return D(D(f, 0), 0) + D(D(f, 1), 1) + D(D(f, 2), 2)


def orbital_energy(D, phi, V):
    return -0.5 * vp.dot(laplace(D, phi), phi) + vp.dot(phi, V * phi)


def helium_scf(order=5, box=20, prec=1e-6, max_iter=60, thr_phi=None, thr_energy=None, thr_norm=1e-10, verbose=True):
    """Restricted HF for helium as in docs/notebooks/helium_atom.ipynb.

    Differences from the notebook (documented): the update ||phi_{n+1}-phi_n|| is
    measured after normalization and with a consistent phase; convergence needs
    orbital update, energy change and normalization; hitting max_iter marks
    the result invalid.
    """
    thr_phi = prec if thr_phi is None else thr_phi
    thr_energy = 0.1 * prec if thr_energy is None else thr_energy
    t0 = time.perf_counter()
    mra = vp.MultiResolutionAnalysis(order=order, box=[-box, box])
    P_mra = vp.ScalingProjector(mra=mra, prec=prec)
    D = vp.ABGVDerivative(mra, 0.5, 0.5)
    Pois = vp.PoissonOperator(mra, prec)

    def coulomb(phi):  # notebook: single-orbital density, kernel 1/(4 pi r)
        return Pois(FOUR_PI * (phi * phi))

    V_nuc = P_mra(f_nuc)
    phi = P_mra(f_phi_guess)
    phi.normalize()  # in place; binding returns the same object
    J = coulomb(phi)
    E = orbital_energy(D, phi, V_nuc + J)
    hist = []
    converged = False
    for it in range(max_iter):
        mu = np.sqrt(-2.0 * E)
        G = vp.HelmholtzOperator(mra=mra, exp=mu, prec=prec)
        phi_new = -2.0 * G((V_nuc + J) * phi)
        raw_norm = phi_new.norm()
        phi_new.normalize()
        if vp.dot(phi_new, phi) < 0.0:
            phi_new = -1.0 * phi_new
        d_phi = (phi_new - phi).norm()
        phi = phi_new
        norm_err = abs(phi.norm() - 1.0)  # checked on the object carried forward
        J = coulomb(phi)
        E_new = orbital_energy(D, phi, V_nuc + J)
        dE = E_new - E
        E = E_new
        hist.append({"iter": it, "E_orb": E, "dE": dE, "d_phi": d_phi, "raw_norm": raw_norm, "norm_err": norm_err})
        if verbose:
            log(f"  scf {it:3d}  e_orb={E:.12f}  dE={dE:+.3e}  dphi={d_phi:.3e}  |n-1|={norm_err:.1e}")
        if d_phi < thr_phi and abs(dE) < thr_energy and norm_err < thr_norm:
            converged = True
            break
    J11 = vp.dot(phi * phi, coulomb(phi))
    E_tot = 2.0 * E - J11
    info = {
        "order": order,
        "box": [-box, box],
        "prec": prec,
        "max_iter": max_iter,
        "thr_phi": thr_phi,
        "thr_energy": thr_energy,
        "thr_norm": thr_norm,
        "converged": converged,
        "n_iter": len(hist),
        "history": hist,
        "orbital_energy": E,
        "J11_scf": J11,
        "E_total": E_tot,
        "final_d_phi": hist[-1]["d_phi"] if hist else None,
        "final_dE": hist[-1]["dE"] if hist else None,
        "final_norm_err": hist[-1]["norm_err"] if hist else None,
        "n_roots": phi.nRootNodes(),
        "root_scale": phi.rootScale(),
        "time_s": time.perf_counter() - t0,
    }
    return mra, phi, info


def make_density(phi, prod_prec, charge_tol=1e-10, fix_roundoff=True, max_fix=1e-6):
    """rho0 = 2 phi^2 with an adaptive product; optional common 2/N0 roundoff scaling."""
    raw_phi_sq = phi.squaredNorm()
    rho = accurate_product(prod_prec, phi, phi, 2.0)
    rho.deleteGenerated()
    N_raw = rho.integrate()
    info = {"prod_prec": prod_prec, "phi_squared_norm_raw": raw_phi_sq, "N_raw": N_raw, "scale_factor": 1.0}
    if abs(N_raw - 2.0) > charge_tol:
        if not fix_roundoff or abs(N_raw - 2.0) > max_fix:
            info["valid"] = False
            info["reason"] = f"|N_raw-2|={abs(N_raw - 2):.3e} too large for a roundoff correction"
            return rho, info
        fac = 2.0 / N_raw
        rho = fac * rho
        info["scale_factor"] = fac
    info["N0"] = rho.integrate()
    info["valid"] = abs(info["N0"] - 2.0) <= charge_tol
    return rho, info


# --------------------------------------------------------------------------
# 2./3. candidate construction (the timed operations)
# --------------------------------------------------------------------------
def native_candidate(rho0, tol):
    c = rho0.deepCopy()
    # NB: MRCPP split_check never splits for prec <= 0, so crop(0) would cut to the roots.
    # tol == 0 is the unpruned control and skips the crop.
    if tol > 0:
        c.crop(tol, True)
    return c, {}


def amdi_candidate(rho0, eta, n_merges):
    """Fresh copy -> graph -> greedy ranking up to n_merges -> native collapse."""
    c = rho0.deepCopy()
    if n_merges == 0:
        return c, {"graph_time": 0.0, "rank_time": 0.0, "collapse_time": 0.0, "n_merges": 0}
    table = vp.amdi.node_table(c)
    g = ag.BlockGraph(table, rho_norm=c.norm())
    res = ag.rank_collapses(g, eta=eta, max_merges=n_merges)
    t0 = time.perf_counter()
    parents = np.array([p["parent"] for p in res["path"]], dtype=np.int32).reshape(-1, 4)
    vp.amdi.collapse_families_inplace(c, parents)
    return c, {
        "graph_time": res["graph_time"],
        "rank_time": res["rank_time"],
        "collapse_time": time.perf_counter() - t0,
        "n_merges": len(res["path"]),
        "sigma": res["sigma"],
        "p2_sum": float(sum(p["p2"] for p in res["path"])),
    }


def run_once(ref, method, param):
    """One standalone end-to-end measurement. Returns (candidate, V, E, timing dict)."""
    t0 = time.perf_counter()
    if method == "native":
        cand, extra = native_candidate(ref["rho0"], param)
    elif method == "amdi":
        cand, extra = amdi_candidate(ref["rho0"], 1.0, int(param))
    elif method == "normonly":
        cand, extra = amdi_candidate(ref["rho0"], 0.0, int(param))
    else:
        raise ValueError(method)
    t1 = time.perf_counter()
    V, E = hartree(ref["P"], cand)
    t2 = time.perf_counter()
    timing = {"t_compress": t1 - t0, "t_poisson_energy": t2 - t1, "t_total": t2 - t0}
    timing.update(extra)
    return cand, V, E, timing


def observables(ref, cand, V, E):
    """Truth comparisons (never timed)."""
    rho0, V_ref, E_ref = ref["rho0"], ref["V_ref"], ref["E_ref"]
    N = cand.integrate()
    sq0 = ref["rho0_sqnorm"]
    loss_norms = sq0 - cand.squaredNorm()  # orthogonal projection: ||rho0||^2 - ||P rho0||^2
    drho = diff_norm(rho0, cand)
    dV = diff_norm(V_ref, V)
    out = {
        "E": E,
        "dE": E - E_ref,
        "abs_err": abs(E - E_ref),
        "N": N,
        "N_minus_N0": N - ref["N0"],
        "charge_ok": abs(N - 2.0) <= ref["charge_tol"],
        "rel_rho_err": drho / math.sqrt(sq0),
        "rel_V_err": dV / ref["V_ref_norm"],
        "proj_loss_sq_from_norms": loss_norms,
        "proj_loss_sq_from_diff": drho**2,
    }
    out.update(tree_counts(cand))
    st = vp.amdi.storage(cand)
    out["n_chunks_used"] = st["n_chunks_used"]
    out["storage_estimate_bytes"] = st["n_chunks_used"] * (st["coef_chunk_bytes"] + st["node_chunk_bytes"])
    return out


def negativity(cand, n_cube=25, half=4.0, n_radial=200, rmax=19.5, map_prec=None):
    """Minimum on a fixed validation grid and (optionally) the integrated negative part."""
    xs = np.linspace(-half, half, n_cube)
    vmin = np.inf
    for x in xs:
        for y in xs:
            for z in xs:
                v = cand([x, y, z])
                if v < vmin:
                    vmin = v
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (-1, 1, -1), (1, -1, 0)]
    for d in dirs:
        d = np.array(d, float) / np.linalg.norm(d)
        for r in np.linspace(0.01, rmax, n_radial):
            v = cand(list(r * d))
            if v < vmin:
                vmin = v
    out = {
        "min_on_grid": float(vmin),
        "grid_convention": f"{n_cube}^3 uniform cube [-{half},{half}]^3 bohr + {len(dirs)} rays x {n_radial} pts to r={rmax}; point values via evalf_precise",
    }
    if map_prec is not None:
        # min(rho, 0) sampled on the candidate's own grid (quadrature points of the end-node
        # children, no adaptivity), projected back and integrated.
        neg = vp.FunctionTree(cand.MRA())
        vp.advanced.copy_grid(neg, cand)
        vp.advanced.map(-1.0, neg, cand, lambda x: min(x, 0.0), -1, False)
        out["integrated_negative_part"] = float(neg.integrate())
        out["negative_part_convention"] = "treeMap(min(x,0)) on the candidate's own grid (fixed, prec=-1), then integrate"
    return out


# --------------------------------------------------------------------------
# reference object
# --------------------------------------------------------------------------
def prepare_reference(cfg, outdir):
    log("== reference preparation ==")
    mra, phi, scf = helium_scf(order=cfg["order"], box=cfg["box"], prec=cfg["scf_prec"], max_iter=cfg["scf_max_iter"])
    log(f"  SCF converged={scf['converged']} iters={scf['n_iter']} E_tot={scf['E_total']:.10f} time={scf['time_s']:.1f}s")
    rho0, dens = make_density(phi, cfg["prod_prec"], charge_tol=cfg["charge_tol"])
    log(f"  density: N_raw-2={dens['N_raw'] - 2:+.3e}  factor={dens['scale_factor']:.15f}  N0-2={dens.get('N0', float('nan')) - 2:+.3e}")
    t0 = time.perf_counter()
    P = vp.PoissonOperator(mra, cfg["eps_poisson"])
    t_psetup = time.perf_counter() - t0
    V_ref, E_ref = hartree(P, rho0)
    J11 = None
    phi_sq = accurate_product(cfg["prod_prec"], phi, phi, 1.0)
    _, e_half = hartree(P, phi_sq)  # E_H[|phi|^2] = J11/2
    J11 = 2.0 * e_half
    ref = {
        "mra": mra,
        "phi": phi,
        "rho0": rho0,
        "P": P,
        "V_ref": V_ref,
        "E_ref": E_ref,
        "N0": rho0.integrate(),
        "rho0_sqnorm": rho0.squaredNorm(),
        "V_ref_norm": V_ref.norm(),
        "charge_tol": cfg["charge_tol"],
    }
    meta = {
        "scf": {k: v for k, v in scf.items()},
        "density": dens,
        "poisson_setup_time_s": t_psetup,
        "E_ref": E_ref,
        "J11": J11,
        "factor_check_EH_minus_2J11": E_ref - 2.0 * J11,
        "rho0_counts": tree_counts(rho0),
        "rho0_norm": math.sqrt(ref["rho0_sqnorm"]),
    }
    log(f"  E_ref = {E_ref:.12f}  2*J11 = {2 * J11:.12f}  diff={E_ref - 2 * J11:+.2e}")
    log(f"  rho0: {meta['rho0_counts']}")
    return ref, meta


def convergence_studies(cfg, ref, meta):
    """Numerical-resolution checks, outside timing."""
    log("== convergence studies ==")
    out = {}
    mra, rho0, E_ref = ref["mra"], ref["rho0"], ref["E_ref"]
    # Poisson stability
    pois = []
    for fac in cfg["poisson_check_factors"]:
        eps = cfg["eps_poisson"] * fac
        Pt = vp.PoissonOperator(mra, eps)
        _, Et = hartree(Pt, rho0)
        pois.append({"eps": eps, "E": Et, "dE_vs_main": Et - E_ref})
        log(f"  Poisson eps={eps:.0e}  E={Et:.12f}  dE={Et - E_ref:+.2e}")
    out["poisson"] = pois
    # product precision (same orbital)
    rho_t, dens_t = make_density(ref["phi"], cfg["prod_prec"] * 0.1, charge_tol=cfg["charge_tol"])
    _, Et = hartree(ref["P"], rho_t)
    out["product_precision"] = {"prod_prec": cfg["prod_prec"] * 0.1, "E": Et, "dE_vs_main": Et - E_ref, "N_raw": dens_t["N_raw"]}
    log(f"  product prec {cfg['prod_prec'] * 0.1:.0e}: dE={Et - E_ref:+.2e}")
    # orbital precision and larger box (new SCF each)
    for key, kw in (("orbital_precision", {"prec": cfg["scf_prec"] * cfg["orbital_check_factor"], "box": cfg["box"]}),
                    ("larger_box", {"prec": cfg["scf_prec"], "box": cfg["big_box"]})):
        if not cfg.get("run_" + key, True):
            out[key] = {"skipped": True}
            continue
        mra_t, phi_t, scf_t = helium_scf(order=cfg["order"], box=kw["box"], prec=kw["prec"], max_iter=cfg["scf_max_iter"], verbose=False)
        rho_t, dens_t = make_density(phi_t, min(cfg["prod_prec"], kw["prec"] * 0.1), charge_tol=cfg["charge_tol"])
        Pt = vp.PoissonOperator(mra_t, cfg["eps_poisson"])
        _, Et = hartree(Pt, rho_t)
        out[key] = {"settings": kw, "scf_converged": scf_t["converged"], "n_iter": scf_t["n_iter"], "E_total": scf_t["E_total"],
                    "E": Et, "dE_vs_main": Et - E_ref, "N_raw": dens_t["N_raw"], "time_s": scf_t["time_s"]}
        log(f"  {key} {kw}: converged={scf_t['converged']} dE={Et - E_ref:+.2e}")
    changes = [abs(p["dE_vs_main"]) for p in pois]
    changes.append(abs(out["product_precision"]["dE_vs_main"]))
    for key in ("orbital_precision", "larger_box"):
        if "dE_vs_main" in out[key]:
            changes.append(abs(out[key]["dE_vs_main"]))
    out["max_reference_change"] = max(changes)
    # a budget b is supported only if every reference change is below b/10
    out["supported_budgets"] = [b for b in cfg["budgets"] if out["max_reference_change"] < 0.1 * b]
    out["numerical_floor"] = out["max_reference_change"]
    log(f"  max reference change {out['max_reference_change']:.2e} -> supported budgets {out['supported_budgets']}")
    return out


# --------------------------------------------------------------------------
# sweeps
# --------------------------------------------------------------------------
def path_checkpoints(rho0, eta, per_decade, extra_fracs=(0.25, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98, 1.0), min_loss_level=0.0):
    """Full collapse path (shared sweep work, timed separately) and checkpoint merge counts."""
    t0 = time.perf_counter()
    c = rho0.deepCopy()
    g = ag.BlockGraph(vp.amdi.node_table(c), rho_norm=c.norm())
    res = ag.rank_collapses(g, eta=eta)
    t_full = time.perf_counter() - t0
    cum = np.cumsum([p["p2"] for p in res["path"]])
    n = len(cum)
    ks = {0, n}
    if n:
        pos = cum[cum > 0]
        if len(pos):
            lo = math.floor(math.log10(max(pos[0], min_loss_level))) if min_loss_level > 0 else math.floor(math.log10(pos[0]))
            hi = math.ceil(math.log10(cum[-1]))
            for e in np.arange(lo, hi + 1e-9, 1.0 / per_decade):
                k = int(np.searchsorted(cum, 10**e, side="right"))
                ks.add(min(max(k, 1), n))
        for f in extra_fracs:
            ks.add(int(round(f * n)))
    return sorted(ks), res, cum, t_full


def measure(ref, method, param, repeats):
    """Median over repeats of standalone runs + observables of the last run."""
    times = []
    for _ in range(repeats):
        cand, V, E, t = run_once(ref, method, param)
        times.append(t)
    obs = observables(ref, cand, V, E)
    rec = {"method": method, "param": param}
    rec.update(obs)
    for k in ("t_compress", "t_poisson_energy", "t_total"):
        vals = [t[k] for t in times]
        rec[k + "_median"] = statistics.median(vals)
        rec[k + "_min"] = min(vals)
        rec[k + "_max"] = max(vals)
    for k in ("graph_time", "rank_time", "collapse_time", "n_merges", "sigma", "p2_sum"):
        if k in times[-1]:
            rec[k] = times[-1][k]
    rec["repeats"] = repeats
    return rec


def refine_boundaries(points, budgets, method, max_new=4):
    """Extra parameters between neighbouring params whose errors straddle a budget."""
    pts = sorted(points, key=lambda r: r["param"])
    new = set()
    for b in budgets:
        for p, q in zip(pts[:-1], pts[1:]):
            if (p["abs_err"] <= b) != (q["abs_err"] <= b):
                if method == "native":
                    lo, hi = math.log10(p["param"]), math.log10(q["param"])
                    for f in (1 / 3, 2 / 3):
                        new.add(float(10 ** (lo + f * (hi - lo))))
                else:
                    lo, hi = p["param"], q["param"]
                    for f in (1 / 3, 2 / 3):
                        k = int(round(lo + f * (hi - lo)))
                        if lo < k < hi:
                            new.add(k)
    have = {r["param"] for r in points}
    return sorted(x for x in new if x not in have)[: max_new * max(1, len(budgets))]


def target_search(ref, points, method, target, repeats, iters=4):
    """Bisect the parameter toward an achieved error close to `target` (both sides of it)."""
    out = []
    pts = sorted(points, key=lambda r: r["param"])
    for p, q in zip(pts[:-1], pts[1:]):
        if (p["abs_err"] - target) * (q["abs_err"] - target) <= 0 and p["abs_err"] != q["abs_err"]:
            lo, hi = p, q
            for _ in range(iters):
                if method == "native":
                    mid = float(10 ** (0.5 * (math.log10(lo["param"]) + math.log10(hi["param"]))))
                else:
                    mid = int(round(0.5 * (lo["param"] + hi["param"])))
                    if mid in (lo["param"], hi["param"]):
                        break
                r = measure(ref, method, mid, repeats)
                out.append(r)
                if abs(r["abs_err"] / target - 1) < 0.04:
                    break
                if (lo["abs_err"] - target) * (r["abs_err"] - target) <= 0:
                    hi = r
                else:
                    lo = r
            break
    return out


def best_qualifying(points, b, floor=0.0):
    q = [r for r in points if r["abs_err"] <= b and r["charge_ok"]]
    if not q:
        return None
    return min(q, key=lambda r: r["t_total_median"])


def matched_pair(nat, amd, b, floor):
    best = None
    for n in nat:
        for a in amd:
            en, ea = n["abs_err"], a["abs_err"]
            if not (n["charge_ok"] and a["charge_ok"]):
                continue
            if en > b or ea > b or min(en, ea) <= floor:
                continue
            ratio = max(en, ea) / min(en, ea)
            if ratio <= 1.10:
                key = (-min(en, ea), ratio)
                if best is None or key < best[0]:
                    best = (key, n, a, ratio)
    return best


def final_timing(ref, configs, repeats, warmup, seed):
    """Interleaved, randomized re-timing of the selected configurations."""
    rng = random.Random(seed)
    for c in configs:
        for _ in range(warmup):
            run_once(ref, c["method"], c["param"])
    samples = {i: [] for i in range(len(configs))}
    for rep in range(repeats):
        order = list(range(len(configs)))
        rng.shuffle(order)
        for i in order:
            c = configs[i]
            _, _, E, t = run_once(ref, c["method"], c["param"])
            t["E"] = E
            samples[i].append(t)
    out = []
    for i, c in enumerate(configs):
        s = samples[i]
        rec = dict(c)
        for k in ("t_compress", "t_poisson_energy", "t_total"):
            v = [x[k] for x in s]
            rec[k + "_median"] = statistics.median(v)
            rec[k + "_min"] = min(v)
            rec[k + "_max"] = max(v)
            q = np.percentile(v, [25, 75])
            rec[k + "_iqr"] = float(q[1] - q[0])
        rec["E_spread"] = max(x["E"] for x in s) - min(x["E"] for x in s)
        rec["repeats"] = repeats
        rec["samples_t_total"] = [x["t_total"] for x in s]
        out.append(rec)
    return out


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------
PRESETS = {
    "smoke": {
        "order": 5, "box": 20, "big_box": 24, "scf_prec": 1e-4, "scf_max_iter": 40, "prod_prec": 1e-6,
        "eps_poisson": 1e-6, "poisson_check_factors": [0.1], "orbital_check_factor": 0.1,
        "run_orbital_precision": False, "run_larger_box": False,
        "charge_tol": 1e-10, "budgets": [1e-3, 1e-4, 1e-5],
        "native_tols": list(np.logspace(1, -5, 7)), "per_decade": 1, "sweep_repeats": 1,
        "final_repeats": 2, "warmup": 1, "refine": False, "neg_check": False, "tighter_poisson_recheck": 1,
    },
    "full": {
        "order": 5, "box": 20, "big_box": 32, "scf_prec": 1e-5, "scf_max_iter": 60, "prod_prec": 1e-7,
        "eps_poisson": 1e-6, "poisson_check_factors": [0.1], "orbital_check_factor": 0.1,
        "run_orbital_precision": True, "run_larger_box": True,
        "charge_tol": 1e-10, "budgets": [1e-3, 1e-4, 1e-5],
        "native_tols": list(np.logspace(1, -6, 22)), "per_decade": 2, "sweep_repeats": 3, "min_loss_level": 1e-16,
        "final_repeats": 5, "warmup": 1, "refine": True, "neg_check": True, "tighter_poisson_recheck": 3,
    },
}

RAW_FIELDS = [
    "method", "param", "E", "dE", "abs_err", "N", "N_minus_N0", "charge_ok", "rel_rho_err", "rel_V_err",
    "proj_loss_sq_from_norms", "proj_loss_sq_from_diff", "n_nodes", "n_leaves", "n_roots", "n_independent_coefs",
    "n_stored_coefs", "n_chunks_used", "storage_estimate_bytes", "t_compress_median", "t_compress_min", "t_compress_max",
    "t_poisson_energy_median", "t_poisson_energy_min", "t_poisson_energy_max", "t_total_median", "t_total_min",
    "t_total_max", "graph_time", "rank_time", "collapse_time", "n_merges", "sigma", "p2_sum", "repeats", "phase",
]


def write_csv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def public_paths(x, repo=None):
    """Replace user-specific absolute prefixes (repository, Python environment, home) by placeholders.

    Used for the metadata and logs meant to be published; versions, CPU, threads, settings,
    revision hashes and results are kept.
    """
    import os

    if repo is None:
        repo = Path(__file__).resolve().parents[2]
        if not (repo / ".git").exists():
            repo = Path.cwd()
    subs = sorted({(str(Path(repo).resolve()), "<repo>"), (str(Path(sys.prefix).resolve()), "<python-env>"),
                   (sys.prefix, "<python-env>"), (os.path.expanduser("~"), "~")}, key=lambda t: -len(t[0]))

    def fix(v):
        if isinstance(v, str):
            for a, b in subs:
                if a and a != "/":
                    v = v.replace(a, b)
            return v
        if isinstance(v, dict):
            return {k: fix(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)):
            return type(v)(fix(w) for w in v) if isinstance(v, list) else tuple(fix(w) for w in v)
        return v

    return fix(x)


def to_jsonable(x):
    if isinstance(x, dict):
        return {str(k): to_jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [to_jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def run_benchmark(mode, outdir, overrides=None):
    cfg = dict(PRESETS[mode])
    cfg.update(overrides or {})
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    meta = {"mode": mode, "config": cfg, "environment": environment_metadata(), "commands": " ".join(sys.argv)}
    log(json.dumps({k: meta["environment"].get(k) for k in ("vampyr_module", "omp_num_threads", "mrcpp_source")}))

    ref, rmeta = prepare_reference(cfg, outdir)
    meta["reference"] = rmeta
    # frozen density on disk, for the out-of-process peak-memory measurement (vampyr.amdi_memory)
    rmeta["rho0_file"] = str(ref["rho0"].saveTree(str(outdir / "rho0")))
    valid = rmeta["scf"]["converged"] and rmeta["density"]["valid"]
    meta["reference_valid"] = bool(valid)
    if not valid:
        log("!! reference invalid (SCF not converged or charge check failed); stopping")
        (outdir / "metadata.json").write_text(json.dumps(to_jsonable(meta), indent=1))
        return meta

    conv = convergence_studies(cfg, ref, rmeta)
    meta["convergence"] = conv
    floor = conv["numerical_floor"]
    budgets = conv["supported_budgets"] if mode == "full" else cfg["budgets"]
    meta["budgets_used"] = budgets
    (outdir / "metadata.json").write_text(json.dumps(to_jsonable(meta), indent=1))

    rows = []

    partial = open(outdir / "raw_sweep_partial.jsonl", "w")

    def rec(r, phase):
        r["phase"] = phase
        rows.append(r)
        partial.write(json.dumps(to_jsonable(r)) + "\n")
        partial.flush()
        log(f"  [{phase}] {r['method']:8s} param={r['param']!s:>10}  |dE|={r['abs_err']:.3e}  N-N0={r['N_minus_N0']:+.1e}  "
            f"nodes={r['n_nodes']}  t={r['t_total_median']:.3f}s (comp {r['t_compress_median']:.3f})")
        if not r["charge_ok"]:
            raise RuntimeError(f"charge check failed: {r}")
        return r

    # --- unpruned control and paths --------------------------------------
    log("== sweeps ==")
    paths = {}
    for method, eta in (("amdi", 1.0), ("normonly", 0.0)):
        ks, res, cum, t_full = path_checkpoints(ref["rho0"], eta, cfg["per_decade"], min_loss_level=cfg.get("min_loss_level", 0.0))
        paths[method] = {"checkpoints": ks, "n_path": len(res["path"]), "sigma": res["sigma"],
                         "full_path_time_s": t_full, "rank_time_s": res["rank_time"], "graph_time_s": res["graph_time"],
                         "path": res["path"]}
        log(f"  {method}: path length {len(res['path'])}, sigma={res['sigma']:.3e}, checkpoints {len(ks)}, full ranking {t_full:.2f}s")
    pa, pn = paths["amdi"]["path"], paths["normonly"]["path"]
    first_diff = next((i for i, (x, y) in enumerate(zip(pa, pn)) if tuple(x["parent"]) != tuple(y["parent"])), None)
    meta["topology_comparison"] = {
        "first_divergent_merge": first_diff,
        "path_lengths": [len(pa), len(pn)],
        "identical_paths": first_diff is None and len(pa) == len(pn),
    }
    # set overlap at each AMDI checkpoint
    overlaps = []
    for k in paths["amdi"]["checkpoints"]:
        sa = {tuple(p["parent"]) for p in pa[:k]}
        sn = {tuple(p["parent"]) for p in pn[:k]}
        overlaps.append({"k": k, "jaccard": (len(sa & sn) / len(sa | sn)) if (sa | sn) else 1.0})
    meta["topology_comparison"]["checkpoint_overlap"] = overlaps

    sweep = {"native": [], "amdi": [], "normonly": []}
    r0 = rec(measure(ref, "native", 0.0, cfg["sweep_repeats"]), "control")
    sweep["native"].append(r0)
    for tol in cfg["native_tols"]:
        sweep["native"].append(rec(measure(ref, "native", float(tol), cfg["sweep_repeats"]), "sweep"))
    for method in ("amdi", "normonly"):
        for k in paths[method]["checkpoints"]:
            sweep[method].append(rec(measure(ref, method, int(k), cfg["sweep_repeats"]), "sweep"))

    # identity check of unpruned inputs
    a0 = next(r for r in sweep["amdi"] if r["param"] == 0)
    meta["identity_check"] = {"native_tol0_E": r0["E"], "amdi_k0_E": a0["E"], "diff": r0["E"] - a0["E"],
                              "E_ref": ref["E_ref"], "native0_minus_ref": r0["E"] - ref["E_ref"]}

    # --- boundary refinement ---------------------------------------------
    if cfg["refine"]:
        for method in ("native", "amdi", "normonly"):
            pts = [r for r in sweep[method] if r["param"] != 0 or method != "native"]
            for p in refine_boundaries(pts, budgets, method):
                sweep[method].append(rec(measure(ref, method, p, cfg["sweep_repeats"]), "refine"))
        # targeted search for matched achieved errors
        for b in budgets:
            for method_a in ("amdi",):
                best_a = best_qualifying(sweep[method_a], b)
                if best_a is None or best_a["abs_err"] <= floor:
                    continue
                for r in target_search(ref, [r for r in sweep["native"] if r["param"] > 0], "native", best_a["abs_err"], cfg["sweep_repeats"]):
                    sweep["native"].append(rec(r, "match-search"))
                best_n = best_qualifying(sweep["native"], b)
                if best_n is not None and best_n["abs_err"] > floor:
                    for r in target_search(ref, sweep[method_a], method_a, best_n["abs_err"], cfg["sweep_repeats"]):
                        sweep[method_a].append(rec(r, "match-search"))

    partial.close()
    all_rows = sweep["native"] + sweep["amdi"] + sweep["normonly"]
    write_csv(outdir / "raw_sweep.csv", all_rows, RAW_FIELDS)

    # --- Poisson recheck on compressed cases -------------------------------
    recheck = []
    eps_t = cfg["eps_poisson"] * 0.1
    Pt = vp.PoissonOperator(ref["mra"], eps_t)
    _, E_ref_t = hartree(Pt, ref["rho0"])
    picks = []
    for method in ("native", "amdi"):
        q = sorted([r for r in sweep[method] if r["abs_err"] > 0 and r["param"] != 0], key=lambda r: r["abs_err"])
        if q:
            idx = np.unique(np.linspace(0, len(q) - 1, cfg["tighter_poisson_recheck"]).astype(int))
            picks += [q[i] for i in idx]
    for r in picks:
        cand, _, _, _ = run_once(ref, r["method"], r["param"])
        _, Et = hartree(Pt, cand)
        err_t = Et - E_ref_t
        recheck.append({"method": r["method"], "param": r["param"], "dE_main": r["dE"], "dE_tight": err_t,
                        "change": err_t - r["dE"], "eps_tight": eps_t})
        log(f"  poisson recheck {r['method']} {r['param']}: dE main {r['dE']:+.3e}  tight {err_t:+.3e}")
    meta["poisson_recheck"] = recheck
    rc_floor = max([abs(x["change"]) for x in recheck], default=0.0)
    floor = max(floor, rc_floor)
    meta["error_floor"] = floor

    # --- selection, matching ----------------------------------------------
    selected = []
    table = []
    for b in budgets:
        row = {"budget": b}
        for method in ("native", "amdi", "normonly"):
            best = best_qualifying(sweep[method], b)
            row[method] = best
            if best is not None:
                selected.append({"method": method, "param": best["param"], "role": f"best@{b:g}"})
        mp = matched_pair(sweep["native"], sweep["amdi"], b, floor)
        row["matched"] = mp
        if mp is not None:
            selected.append({"method": "native", "param": mp[1]["param"], "role": f"match@{b:g}"})
            selected.append({"method": "amdi", "param": mp[2]["param"], "role": f"match@{b:g}"})
        table.append(row)
    selected.append({"method": "native", "param": 0.0, "role": "unpruned"})
    # de-duplicate
    uniq = {}
    for s in selected:
        key = (s["method"], s["param"])
        uniq.setdefault(key, {"method": s["method"], "param": s["param"], "roles": []})["roles"].append(s["role"])
    configs = list(uniq.values())
    log(f"== final timing of {len(configs)} selected configurations ({cfg['final_repeats']} repeats, interleaved) ==")
    final = final_timing(ref, configs, cfg["final_repeats"], cfg["warmup"], seed=12345)
    lookup = {(f["method"], f["param"]): f for f in final}
    for f in final:
        src = next(r for r in all_rows if r["method"] == f["method"] and r["param"] == f["param"])
        for k in ("abs_err", "dE", "N_minus_N0", "rel_rho_err", "rel_V_err", "n_nodes", "n_leaves", "n_independent_coefs",
                  "storage_estimate_bytes"):
            f[k] = src[k]
        log(f"  {f['method']:8s} {f['param']!s:>10}  t_total median {f['t_total_median']:.3f}s "
            f"[{f['t_total_min']:.3f},{f['t_total_max']:.3f}]  |dE|={f['abs_err']:.2e}  roles={f['roles']}")
        if cfg["neg_check"]:
            cand, _, _, _ = run_once(ref, f["method"], f["param"])
            f.update(negativity(cand, map_prec=-1.0))

    matched_rows = []
    for row in table:
        b = row["budget"]
        out = {"budget": b}
        for method in ("native", "amdi", "normonly"):
            best = row[method]
            if best is None:
                out[method + "_param"] = None
                out[method + "_abs_err"] = None
                out[method + "_t_median"] = None
                continue
            f = lookup[(method, best["param"])]
            out[method + "_param"] = best["param"]
            out[method + "_abs_err"] = best["abs_err"]
            out[method + "_t_median"] = f["t_total_median"]
            out[method + "_t_min"] = f["t_total_min"]
            out[method + "_t_max"] = f["t_total_max"]
            out[method + "_t_compress"] = f["t_compress_median"]
            out[method + "_t_poisson"] = f["t_poisson_energy_median"]
            out[method + "_n_independent_coefs"] = best["n_independent_coefs"]
            out[method + "_n_nodes"] = best["n_nodes"]
            out[method + "_rel_V_err"] = best["rel_V_err"]
        if out["native_t_median"] and out["amdi_t_median"]:
            out["speed_ratio_native_over_amdi"] = out["native_t_median"] / out["amdi_t_median"]
        if out["native_t_median"] and out["normonly_t_median"]:
            out["speed_ratio_native_over_normonly"] = out["native_t_median"] / out["normonly_t_median"]
        mp = row["matched"]
        if mp is None:
            out["matched"] = "unavailable"
        else:
            _, n, a, ratio = mp
            fn, fa = lookup[("native", n["param"])], lookup[("amdi", a["param"])]
            out.update({"matched": "yes", "matched_native_param": n["param"], "matched_amdi_param": a["param"],
                        "matched_native_err": n["abs_err"], "matched_amdi_err": a["abs_err"], "matched_err_ratio": ratio,
                        "matched_native_t": fn["t_total_median"], "matched_amdi_t": fa["t_total_median"],
                        "matched_speed_ratio": fn["t_total_median"] / fa["t_total_median"]})
        matched_rows.append(out)

    meta["paths"] = {m: {k: v for k, v in p.items() if k != "path"} for m, p in paths.items()}
    meta["wall_time_s"] = time.perf_counter() - t_start
    (outdir / "metadata.json").write_text(json.dumps(to_jsonable(meta), indent=1))
    (outdir / "raw_sweep.json").write_text(json.dumps(to_jsonable(all_rows), indent=1))
    (outdir / "final_timing.json").write_text(json.dumps(to_jsonable(final), indent=1))
    (outdir / "matched_budgets.json").write_text(json.dumps(to_jsonable(matched_rows), indent=1))
    (outdir / "paths.json").write_text(json.dumps(to_jsonable({m: p["path"] for m, p in paths.items()})))
    keys = sorted({k for r in matched_rows for k in r})
    write_csv(outdir / "matched_budgets.csv", matched_rows, ["budget"] + [k for k in keys if k != "budget"])
    write_csv(outdir / "final_timing.csv", final, ["method", "param", "roles", "abs_err", "dE", "t_total_median", "t_total_min",
                                                   "t_total_max", "t_total_iqr", "t_compress_median", "t_poisson_energy_median",
                                                   "n_nodes", "n_leaves", "n_independent_coefs", "storage_estimate_bytes",
                                                   "rel_V_err", "rel_rho_err", "N_minus_N0", "E_spread", "min_on_grid", "repeats"])
    write_matched_markdown(outdir, matched_rows, meta)
    try:
        plot_results(outdir)
    except Exception as e:  # plotting never invalidates data
        log(f"plotting failed: {e}")
    log(f"done in {meta['wall_time_s']:.1f}s -> {outdir}")
    return meta


def fmt(x, f="{:.3g}"):
    return "—" if x is None else f.format(x)


def write_matched_markdown(outdir, rows, meta):
    lines = ["| budget (Ha) | native |ΔE| | native t (s) | AMDI |ΔE| | AMDI t (s) | norm-only |ΔE| | norm-only t (s) | t_nat/t_AMDI | matched pair (errs, ratio, t_nat/t_AMDI) |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        m = "unavailable"
        if r.get("matched") == "yes":
            m = f"{r['matched_native_err']:.3g} / {r['matched_amdi_err']:.3g} ({r['matched_err_ratio']:.3f}), {r['matched_speed_ratio']:.3f}"
        lines.append(f"| {r['budget']:g} | {fmt(r.get('native_abs_err'))} | {fmt(r.get('native_t_median'), '{:.3f}')} | "
                     f"{fmt(r.get('amdi_abs_err'))} | {fmt(r.get('amdi_t_median'), '{:.3f}')} | {fmt(r.get('normonly_abs_err'))} | "
                     f"{fmt(r.get('normonly_t_median'), '{:.3f}')} | {fmt(r.get('speed_ratio_native_over_amdi'), '{:.3f}')} | {m} |")
    (outdir / "matched_budgets.md").write_text("\n".join(lines) + "\n")


def plot_results(outdir):
    """Plot from the raw files only (traceable)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = Path(outdir)
    rows = json.loads((outdir / "raw_sweep.json").read_text())
    final = json.loads((outdir / "final_timing.json").read_text())
    meta = json.loads((outdir / "metadata.json").read_text())
    floor = meta.get("error_floor", 0.0)
    budgets = meta.get("budgets_used", [])
    style = {"native": ("#1f77b4", "o", "native crop"), "amdi": ("#d62728", "s", "AMDI (η=1)"),
             "normonly": ("#7f7f7f", "^", "norm-only (η=0)")}
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
    ax = axs[0]
    for m, (c, mk, lab) in style.items():
        pts = [r for r in rows if r["method"] == m and r["abs_err"] > 0]
        ax.scatter([r["t_total_median"] for r in pts], [r["abs_err"] for r in pts], c=c, marker=mk, s=22, alpha=0.45, label=lab + " (sweep)")
        fp = [r for r in final if r["method"] == m and r["abs_err"] > 0]
        if fp:
            ax.errorbar([r["t_total_median"] for r in fp], [r["abs_err"] for r in fp],
                        xerr=[[r["t_total_median"] - r["t_total_min"] for r in fp], [r["t_total_max"] - r["t_total_median"] for r in fp]],
                        fmt=mk, color=c, mec="k", ms=8, capsize=3, label=lab + " (re-timed)")
    u = [r for r in final if r["param"] == 0]
    for r in u:
        ax.axvline(r["t_total_median"], color="k", ls=":", lw=1)
    for b in budgets:
        ax.axhline(b, color="0.6", lw=0.8, ls="--")
    if floor > 0:
        ax.axhspan(1e-30, floor, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(bottom=max(min([r["abs_err"] for r in rows if r["abs_err"] > 0] + [1e-12]) / 3, 1e-14))
    ax.set_xlabel("end-to-end wall time (s): copy + prune + Poisson + energy")
    ax.set_ylabel("|E_H[ρ_m] − E_ref| (Ha)")
    ax.set_title("Hartree-energy error vs runtime\n(dotted: unpruned; grey band: numerical floor)")
    ax.legend(fontsize=7)
    ax = axs[1]
    for m, (c, mk, lab) in style.items():
        pts = [r for r in rows if r["method"] == m and r["abs_err"] > 0]
        ax.scatter([r["n_independent_coefs"] for r in pts], [r["abs_err"] for r in pts], c=c, marker=mk, s=22, alpha=0.7, label=lab)
    for b in budgets:
        ax.axhline(b, color="0.6", lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("retained independent coefficients")
    ax.set_ylabel("|ΔE_H| (Ha)")
    ax.set_title("error vs retained coefficients")
    ax.legend(fontsize=7)
    ax = axs[2]
    for m, (c, mk, lab) in style.items():
        pts = [r for r in rows if r["method"] == m and r["rel_V_err"] > 0]
        ax.scatter([r["rel_rho_err"] for r in pts], [r["rel_V_err"] for r in pts], c=c, marker=mk, s=22, alpha=0.7, label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("relative density L2 error")
    ax.set_ylabel("relative potential L2 error")
    ax.set_title("potential vs density error")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(outdir / "error_vs_runtime.png", dpi=150)
    fig.savefig(outdir / "error_vs_runtime.pdf")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=sorted(PRESETS), default="smoke")
    ap.add_argument("--out", default=None, help="output directory (default benchmarks/amdi_helium/results/<mode>)")
    ap.add_argument("--plot-only", action="store_true", help="only re-plot an existing output directory")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=JSON", help="override a preset entry, e.g. --set scf_prec=1e-5")
    a = ap.parse_args(argv)
    out = a.out or os.path.join("benchmarks", "amdi_helium", "results", a.mode)
    if a.plot_only:
        plot_results(out)
        return
    over = {}
    for s in a.set:
        k, v = s.split("=", 1)
        over[k] = json.loads(v)
    run_benchmark(a.mode, out, over)


if __name__ == "__main__":
    main()
