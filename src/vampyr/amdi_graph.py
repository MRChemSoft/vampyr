"""AMDI block-magnitude graph and greedy collapse ranking (experimental 3D pilot).

The graph is built from a node table of a compressed MRCPP FunctionTree
(see ``vampyr3d.amdi.node_table``). Each physical, non-generated node is a
vertex. Its amplitude is the L2 norm of its whole detail space,

    r_i = (sum_{q=1}^{2^D-1} ||d_iq||^2)^(1/2),    a_i = r_i / ||rho_0||,

so the ranking is invariant to orthogonal changes of basis inside a local
detail space. Root scaling blocks are not graph vertices.

Edges (each unordered pair once):
  * parent-child of extant nodes,        geometry factor g = 1/2
  * same-level face neighbours (no wrap), geometry factor g = 1
  w_ij = g_ij * exp(-((a_i - a_j)/sigma)^2) / (2*D + 2^D + 1)   (= /15 in 3D)

sigma = 90th percentile of the positive a_i on the initial tree, frozen.

A collapse of parent P removes the detail blocks of the 2^D children
R = children(P); every other vertex is in O. Crossing weights are evaluated
with the retained endpoint at a_i and the removed endpoint at 0:
B_ij = w_ij(a_i, 0). With b_i = sum_{j in R} B_ij,

    p_R^2 = sum_{j in R} a_j^2
    d_R^2 = sum_{i in O} (b_i a_i)^2 + sum_{j in R} (sum_{i in O} B_ij a_i)^2
    s_R   = (p_R^2 + eta^2 d_R^2)^(1/2)

Collapses are accepted greedily by increasing s_R, ties broken by
(finer level first, then integer translation, lexicographic).
eta = 0 is the norm-only ablation on exactly the same octree operations.
"""

import heapq
import time

import numpy as np

from vampyr.amdi_citation import notify_amdi_use

FLAG_END = 1
FLAG_ROOT = 2
FLAG_BRANCH = 4
FLAG_GEN = 8


class BlockGraph:
    """Static adjacency + amplitudes of a node table; mutable alive/leaf state."""

    def __init__(self, table, rho_norm=None, sigma=None, dim=3):
        t0 = time.perf_counter()
        self.dim = dim
        self.tdim = 1 << dim
        self.max_neighbours = 2 * dim + self.tdim + 1
        scale = np.asarray(table["scale"], dtype=np.int64)
        trans = np.asarray(table["translation"], dtype=np.int64).reshape(len(scale), dim)
        flags = np.asarray(table["flags"], dtype=np.int64)
        norms = np.asarray(table["component_norms"], dtype=float).reshape(len(scale), self.tdim)
        if np.any(flags & FLAG_GEN):
            raise ValueError("node table contains generated nodes")
        if np.any(norms < 0):
            raise ValueError("node table contains invalid (negative) cached norms")
        self.n = len(scale)
        self.scale = scale
        self.trans = trans
        self.flags = flags
        self.kp1_d = int(table.get("kp1_d", 0))
        self.r = np.sqrt(np.sum(norms[:, 1:] ** 2, axis=1))
        self.root_scaling_sq = float(np.sum(norms[(flags & FLAG_ROOT) > 0, 0] ** 2))
        if rho_norm is None:
            rho_norm = np.sqrt(self.root_scaling_sq + np.sum(self.r**2))
        self.rho_norm = float(rho_norm)
        self.a = self.r / self.rho_norm if self.rho_norm > 0 else np.zeros(self.n)
        pos = self.a[self.a > 0]
        if sigma is None:
            sigma = float(np.percentile(pos, 90)) if len(pos) else 0.0
        self.sigma = float(sigma)
        self.all_zero = len(pos) == 0

        keys = [(int(s),) + tuple(int(x) for x in l) for s, l in zip(scale, trans)]
        self.keys = keys
        lookup = {k: i for i, k in enumerate(keys)}
        self.lookup = lookup
        n = self.n
        self.parent = np.full(n, -1, dtype=np.int64)
        self.children = np.full((n, self.tdim), -1, dtype=np.int64)
        self.faces = np.full((n, 2 * dim), -1, dtype=np.int64)
        for i, k in enumerate(keys):
            s = k[0]
            l = k[1:]
            pk = (s - 1,) + tuple(x >> 1 for x in l)  # floor division for negative translations
            p = lookup.get(pk, -1)
            if p >= 0:
                self.parent[i] = p
                c = 0
                for d in range(dim):
                    c |= (l[d] & 1) << d
                self.children[p, c] = i
            for d in range(dim):
                for sgn, col in ((-1, 2 * d), (1, 2 * d + 1)):
                    lk = list(l)
                    lk[d] += sgn
                    self.faces[i, col] = lookup.get((s,) + tuple(lk), -1)
        self.alive = np.ones(n, dtype=bool)
        self.n_alive_children = np.sum(self.children >= 0, axis=1)
        self.build_time = time.perf_counter() - t0

    # ---- graph quantities -------------------------------------------------
    def weight_to_zero(self, i, g):
        """w_ij(a_i, 0) for a pair with geometry factor g."""
        if self.sigma <= 0:
            return 0.0
        return g * np.exp(-((self.a[i] / self.sigma) ** 2)) / self.max_neighbours

    def is_leaf(self, i):
        return self.n_alive_children[i] == 0

    def eligible(self, p):
        if not self.alive[p] or self.n_alive_children[p] != self.tdim:
            return False
        ch = self.children[p]
        return bool(np.all(ch >= 0) and np.all(self.n_alive_children[ch] == 0))

    def crossing(self, p):
        """Crossing edges of the collapse of p: list of (i in O, j in R, B_ij)."""
        R = self.children[p]
        Rset = set(int(j) for j in R)
        out = []
        for j in R:
            j = int(j)
            out.append((int(p), j, self.weight_to_zero(p, 0.5)))  # parent-child edge
            for nb in self.faces[j]:
                nb = int(nb)
                if nb >= 0 and self.alive[nb] and nb not in Rset:
                    out.append((nb, j, self.weight_to_zero(nb, 1.0)))
        return out

    def scores(self, p):
        """(p_R^2, d_R^2) for collapsing p."""
        R = self.children[p]
        p2 = float(np.sum(self.a[R] ** 2))
        if self.all_zero:
            return p2, 0.0
        b = {}
        col = {int(j): 0.0 for j in R}
        for i, j, B in self.crossing(p):
            b[i] = b.get(i, 0.0) + B
            col[j] += B * self.a[i]
        d2 = sum((bi * self.a[i]) ** 2 for i, bi in b.items()) + sum(v * v for v in col.values())
        return p2, float(d2)

    def tie_key(self, p):
        k = self.keys[p]
        return (-k[0],) + k[1:]

    def collapse(self, p):
        """Mark the children of p as removed. Returns the removed rows."""
        R = self.children[p].copy()
        self.alive[R] = False
        self.n_alive_children[p] = 0
        return R

    def eligible_parents(self):
        return [p for p in range(self.n) if self.eligible(p)]

    def n_independent_coefs(self):
        """Root scaling blocks + all alive detail blocks, in scalars."""
        n_roots = int(np.sum((self.flags & FLAG_ROOT) > 0))
        return self.kp1_d * (n_roots + (self.tdim - 1) * int(np.sum(self.alive)))


def rank_collapses(graph, eta=1.0, max_merges=None, max_loss=None):
    """Greedy incremental ranking. Returns dict with the accepted path.

    path entries: parent key, score s_R, p_R^2, d_R^2 (dimensionless).
    Stops after max_merges collapses, or before the cumulative dimensionless
    projection loss would exceed max_loss, or when nothing is eligible.
    eta != 0 is the graph-guided AMDI selection and shows the citation notice
    once per process; eta = 0 (norm-only control) stays silent.
    """
    t0 = time.perf_counter()
    eta2 = float(eta) ** 2
    if eta2 != 0.0:
        notify_amdi_use()
    heap = []
    version = np.zeros(graph.n, dtype=np.int64)

    def push(p):
        version[p] += 1
        p2, d2 = graph.scores(p)
        s = np.sqrt(p2 + eta2 * d2)
        heapq.heappush(heap, (s, graph.tie_key(p), int(version[p]), int(p), p2, d2))

    for p in graph.eligible_parents():
        push(p)

    path = []
    cum = 0.0
    while heap:
        if max_merges is not None and len(path) >= max_merges:
            break
        s, _, ver, p, p2, d2 = heapq.heappop(heap)
        if ver != version[p] or not graph.eligible(p):
            continue
        if max_loss is not None and cum + p2 > max_loss:
            break
        R = graph.collapse(p)
        version[p] += 1
        cum += p2
        path.append({"parent": graph.keys[p], "score": float(s), "p2": float(p2), "d2": float(d2)})
        # rescore families whose crossing boundary contained a removed vertex
        touched = set()
        for j in R:
            for nb in graph.faces[j]:
                if nb >= 0 and graph.alive[nb]:
                    q = graph.parent[nb]
                    if q >= 0:
                        touched.add(int(q))
        gp = graph.parent[p]
        if gp >= 0:
            touched.add(int(gp))
        for q in sorted(touched):
            if graph.eligible(q):
                push(q)
    return {
        "eta": float(eta),
        "sigma": graph.sigma,
        "path": path,
        "rank_time": time.perf_counter() - t0,
        "graph_time": graph.build_time,
    }


def rank_full_rebuild(graph, eta=1.0, max_merges=None):
    """Test oracle: rescore every eligible family from scratch at each step."""
    eta2 = float(eta) ** 2
    if eta2 != 0.0:
        notify_amdi_use()
    path = []
    while max_merges is None or len(path) < max_merges:
        cands = []
        for p in graph.eligible_parents():
            p2, d2 = graph.scores(p)
            cands.append((np.sqrt(p2 + eta2 * d2), graph.tie_key(p), p, p2, d2))
        if not cands:
            break
        s, _, p, p2, d2 = min(cands)
        graph.collapse(p)
        path.append({"parent": graph.keys[p], "score": float(s), "p2": float(p2), "d2": float(d2)})
    return path


def explicit_laplacians(graph, p):
    """Dense fine/coarse frozen Laplacians for the collapse of p (small-tree check).

    Fine graph: all alive vertices, edges among alive vertices; crossing edges
    (one endpoint in R=children(p)) carry B_ij = w(a_i, 0), all other edges
    w(a_i, a_j). Coarse graph: same vertex set, R isolated. Both act on the
    retained amplitude vector x (x_O = a_O, x_R = 0). Returns (L_f, L_c, x).
    """
    idx = np.flatnonzero(graph.alive)
    pos = {int(v): k for k, v in enumerate(idx)}
    R = set(int(j) for j in graph.children[p])
    m = len(idx)
    Lf = np.zeros((m, m))
    Lc = np.zeros((m, m))

    def w(i, j, g):
        if i in R and j not in R:
            return graph.weight_to_zero(j, g)
        if j in R and i not in R:
            return graph.weight_to_zero(i, g)
        return g * np.exp(-(((graph.a[i] - graph.a[j]) / graph.sigma) ** 2)) / graph.max_neighbours

    def add(L, i, j, wij):
        a, b = pos[i], pos[j]
        L[a, a] += wij
        L[b, b] += wij
        L[a, b] -= wij
        L[b, a] -= wij

    for i in idx:
        i = int(i)
        par = int(graph.parent[i])
        pairs = []
        if par >= 0 and graph.alive[par]:
            pairs.append((par, 0.5))
        for nb in graph.faces[i]:
            nb = int(nb)
            if nb > i and graph.alive[nb]:
                pairs.append((nb, 1.0))
        for j, g in pairs:
            wf = w(i, j, g)
            add(Lf, i, j, wf)
            if i not in R and j not in R:
                add(Lc, i, j, wf)
    x = np.array([0.0 if int(v) in R else graph.a[int(v)] for v in idx])
    return Lf, Lc, x
