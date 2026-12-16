"""A global age surface for Mars from crater positions, sizes, and superposition order.

Model
-----
Crater time tau = N(>=1 km)/km^2 (see ages.py). Craters >= dmin arrive as a Poisson
process that is uniform in space and in crater time. The terrain at x has been exposed
since tau_s(x), and crater v has exposed its own floor since its formation at t_v. Every
crater is therefore younger than the surface it landed on, so the terrain acts as the
missing oldest node of every connected piece of the superposition graph:

    tau_s(x) > t_root > t_child > ...

The joint likelihood of terrain and crater times is a product of exponentials (the
exposures) on the region allowed by the order relations. For a tree it integrates
exactly, from the youngest crater up to the terrain:

    F_v(t)   = int_0^t exp(-s L_v) prod_{c child of v} F_c(s) ds
    l_j(tau) = -tau Lam_j + sum_{roots i in cell j} log F_i(tau)

A crater with no count area and no younger neighbors contributes F = t, so a cell of
such craters reduces to the usual Poisson count. A crater with several parents is
attached to its smallest parent when ages pass upward; when times are drawn downward,
it must be younger than all of its parents.

log tau_s is a Gaussian Markov random field (Matern-like, alpha = 2) on a Fibonacci
lattice, fitted with a Laplace approximation.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import networkx as nx
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree, ConvexHull

from .ages import pf_rel
from .catalog import R_MARS_KM

AREA_MARS = 4 * np.pi * R_MARS_KM ** 2
GRID = np.geomspace(1e-6, 0.6, 700)


def fibonacci_sphere(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    lon = (i * 2 * np.pi / ((1 + 5 ** 0.5) / 2)) % (2 * np.pi)
    r = np.sqrt(1 - z * z)
    return np.c_[r * np.cos(lon), r * np.sin(lon), z]


def xyz_lonlat(p):
    return np.degrees(np.arctan2(p[:, 1], p[:, 0])) % 360, np.degrees(np.arcsin(p[:, 2]))


def lonlat_xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]


def cover_pixels(pix, xyz, D, order=None):
    """For each pixel: diameter of the largest crater whose rim encloses it (0 if none).

    With `order` (one value per crater) also returns the index of the enclosing crater
    with the smallest order value, or -1.
    """
    tree = cKDTree(pix)
    cov = np.zeros(len(pix))
    for c in np.argsort(D):                      # larger craters overwrite smaller
        idx = tree.query_ball_point(xyz[c], 2 * np.sin(min(np.pi, D[c] / 2 / R_MARS_KM) / 2))
        if idx:
            cov[idx] = D[c]
    return cov


# ---------------------------------------------------------------- superposition DAG
def age_dag(D, xyz, edges):
    """Parents of each crater (positions 0..n-1) for the age model.

    edges: (older, younger) from the graph. A crater whose center lies inside a larger
    crater with no recorded order is taken as younger than it, the assumption already
    made by ages.interior_counts. Returns the reduced DAG and the number of such links.
    """
    G = nx.DiGraph(); G.add_nodes_from(range(len(D)))
    G.add_edges_from(map(tuple, edges))
    tree = cKDTree(xyz)
    extra = 0
    for h in np.argsort(-D):
        th = D[h] / 2 / R_MARS_KM
        for c in tree.query_ball_point(xyz[h], 2 * np.sin(min(np.pi, th) / 2)):
            if D[c] < D[h] and not G.has_edge(h, c) and not G.has_edge(c, h):
                G.add_edge(int(h), int(c)); extra += 1
    while not nx.is_directed_acyclic_graph(G):   # only presumed links can close a cycle
        cyc = nx.find_cycle(G)
        known = set(map(tuple, edges))
        u, v = next((e for e in cyc if e not in known), cyc[0])
        G.remove_edge(u, v); extra -= 1
    return nx.transitive_reduction(G), extra


def levels(G):
    """Nodes grouped by longest-path depth, oldest first."""
    dep = {}
    for v in nx.topological_sort(G):
        dep[v] = max((dep[p] + 1 for p in G.predecessors(v)), default=0)
    out = [[] for _ in range(max(dep.values()) + 1)]
    for v, d in dep.items():
        out[d].append(v)
    return [np.array(sorted(l)) for l in out]


class CraterLoss:
    """Survival of craters by size band and formation time, the same everywhere on Mars.

    A crater of band b formed at crater time s is still counted with probability r_b(s), so
    a surface of age t holds c_b H_b(t) = c_b int_0^t r_b ds in place of t. c_b absorbs the
    misfit of the production function and catalog completeness. The last band has c = 1 and
    no loss; it sets the time scale.
    """
    def __init__(self, bands, a, c, form="exp", zone=None):
        """With latitude zones, rows run zone by zone (a and c have len(bands) * n_zones
        values) and `zone` gives the zone of each crater of the model."""
        self.bands, self.a, self.c, self.form = np.asarray(bands, float), np.asarray(a, float), np.asarray(c, float), form
        self.zone = zone
        self.H, self.logr = self.tables(GRID)

    def tables(self, t):
        x = t[None, :] / self.a[:, None]
        if self.form == "exp": h, lr = -np.expm1(-x), -x
        else: h, lr = np.arctan(x), -np.log1p(x * x)
        return self.c[:, None] * self.a[:, None] * h, lr

    def band(self, D):
        return np.clip(np.searchsorted(self.bands[:, 0], D, side="right") - 1, 0, len(self.bands) - 1)


class OrderModel:
    """Message passing over the superposition DAG."""

    def __init__(self, D, L, G, extra=None, loss=None):
        """extra: {crater: log likelihood on GRID} from dates measured outside the model.
        loss: CraterLoss. Then L has one column per size band, and each crater's formation
        time is weighted by the chance that a crater of its size survived since then."""
        self.D, self.L, self.G, self.loss = D, np.asarray(L, float), G, loss
        self.n = len(D)
        self.lev = levels(G)
        self.parents = [list(G.predecessors(v)) for v in range(self.n)]
        self.primary = np.array([min(p, key=lambda q: D[q]) if p else -1 for p in self.parents])
        self.roots = np.where(self.primary < 0)[0]
        g = GRID
        self.dt = np.diff(g)
        self.logf = np.zeros((self.n, len(g)), np.float32)   # log integrand of F_v
        self.logF = np.zeros((self.n, len(g)), np.float32)
        acc = np.zeros((self.n, len(g)), np.float32)         # sum of children's log F
        for lv in self.lev[::-1]:
            if loss is None: lf = acc[lv] - g[None, :] * self.L[lv][:, None]
            else: lf = acc[lv] - self.L[lv] @ loss.H + loss.logr[loss.band(D[lv]) + (0 if loss.zone is None else len(loss.bands) * loss.zone[lv])]
            if extra:
                for j, v in enumerate(lv):
                    if v in extra: lf[j] += extra[v]
            m = lf.max(axis=1, keepdims=True)
            f = np.exp(lf - m)
            # the first cell [0, g0] is integrated as g0 * f(g0)
            F = np.c_[f[:, 0] * g[0], f[:, :1] * g[0] + np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * self.dt, 1)]
            self.logf[lv] = lf
            self.logF[lv] = np.log(F + 1e-300) + m
            has = self.primary[lv] >= 0
            np.add.at(acc, self.primary[lv][has], self.logF[lv][has])

    def cell_loglik(self, cell, Lam):
        """Table (cells x GRID) of the terrain log-likelihood."""
        ll = -GRID[None, :] * np.asarray(Lam)[:, None] if self.loss is None else -np.asarray(Lam) @ self.loss.H
        np.add.at(ll, cell[self.roots], self.logF[self.roots].astype(float))
        return ll

    def draw(self, tau_cell, cell, rng, order=True):
        """One draw of all crater times given terrain times; every relation is satisfied."""
        t = np.empty(self.n)
        g = GRID
        for lv in self.lev:
            hi = tau_cell[cell[lv]].copy()
            if order:
                w = [min((t[p] for p in self.parents[v]), default=np.inf) for v in lv]
                hi = np.minimum(hi, w)
            lf = self.logf[lv]
            f = np.exp(lf - lf.max(axis=1, keepdims=True)).astype(float)
            C = np.c_[f[:, 0] * g[0], f[:, :1] * g[0] + np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * self.dt, 1)]
            j = np.clip(np.searchsorted(g, hi), 1, len(g) - 1)
            r = np.arange(len(lv))
            w = np.clip((hi - g[j - 1]) / (g[j] - g[j - 1]), 0, 1)
            Ch = np.where(hi < g[0], C[:, 0] * hi / g[0], C[r, j - 1] * (1 - w) + C[r, j] * w)
            u = rng.random(len(lv)) * Ch
            k = (C < u[:, None]).sum(axis=1)
            k1 = np.clip(k, 1, len(g) - 1)
            c0, c1 = C[r, k1 - 1], C[r, k1]
            x = g[k1 - 1] + (g[k1] - g[k1 - 1]) * np.clip((u - c0) / np.maximum(c1 - c0, 1e-300), 0, 1)
            x = np.where(k == 0, g[0] * u / np.maximum(C[:, 0], 1e-300), x)
            t[lv] = np.minimum(x, hi)
        return t


# ---------------------------------------------------------------- spatial field
class Field:
    def __init__(self, pts, weights=None):
        """weights: optional function (i, j) -> edge weights, e.g. to loosen contacts."""
        n = len(pts)
        s = ConvexHull(pts).simplices
        e = np.unique(np.sort(np.r_[s[:, [0, 1]], s[:, [1, 2]], s[:, [0, 2]]], 1), axis=0)
        w = np.ones(len(e)) if weights is None else weights(e[:, 0], e[:, 1])
        A = sp.coo_matrix((np.r_[w, w], (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), (n, n)).tocsr()
        self.Lap = sp.diags(np.asarray(A.sum(1)).ravel()) - A
        self.n, self.edges = n, e
        # spacing of a triangular lattice with this area per node
        self.h = np.sqrt(AREA_MARS / n * 2 / np.sqrt(3))

    def precision(self, sigma, rng_km, n_probe=200):
        k2 = 1.5 * self.h ** 2 * 8 / rng_km ** 2      # sum over 6 neighbors = 1.5 h^2 Laplacian
        B = (self.Lap + k2 * sp.identity(self.n)).tocsc()
        lu = splu(B)
        j = np.linspace(0, self.n - 1, n_probe).astype(int)
        I = np.zeros((self.n, n_probe)); I[j, np.arange(n_probe)] = 1
        v = (lu.solve(I) ** 2).sum(0).mean()          # mean marginal variance of (B B)^-1
        return (B @ B).tocsc() * (v / sigma ** 2)


def _interp(tab, x, lg):
    u = np.clip((x - lg[0]) / (lg[1] - lg[0]), 0, len(lg) - 1.001)
    k = u.astype(int); w = u - k; r = np.arange(len(x))
    return tab[r, k] * (1 - w) + tab[r, k + 1] * w


def laplace(ll, Q, iters=60):
    """Posterior mode of log tau per cell with an estimated mean. Returns mode, mean, the
    posterior precision, and the approximate log marginal likelihood."""
    lg = np.log(GRID)
    d1 = np.gradient(ll, lg, axis=1); d2 = np.gradient(d1, lg, axis=1)
    n = ll.shape[0]
    one = np.ones(n)
    mu = lg[np.argmax(ll.sum(0))]
    x = np.full(n, mu)
    obj = lambda x, mu: _interp(ll, x, lg).sum() - 0.5 * (x - mu) @ (Q @ (x - mu))
    cur = obj(x, mu)
    for _ in range(iters):
        W = np.maximum(-_interp(d2, x, lg), 1e-3)
        lu = splu((Q + sp.diags(W)).tocsc())
        b = W * x + _interp(d1, x, lg)
        Q1 = Q @ one
        xa, xb = lu.solve(b), lu.solve(Q1)            # x = xa + mu * xb
        mu_n = (Q1 @ xa) / (one @ Q1 - Q1 @ xb)       # joint mode over (x, mu)
        step = (xa + mu_n * xb) - x; dmu = mu_n - mu
        a = 1.0
        while a > 1e-4 and obj(x + a * step, mu + a * dmu) < cur - 1e-9:
            a /= 2
        x, mu = x + a * step, mu + a * dmu
        new = obj(x, mu)
        if np.abs(a * step).max() < 1e-5:
            break
        cur = new
    W = np.maximum(-_interp(d2, x, lg), 1e-3)
    H = (Q + sp.diags(W)).tocsc()
    ld = lambda M: np.log(np.abs(splu(M).U.diagonal())).sum()
    ev = obj(x, mu) + 0.5 * ld(Q) - 0.5 * ld(H)
    return x, mu, H, float(ev)


def draws(x, H, n, rng):
    """Samples from N(x, H^-1)."""
    from scipy.linalg import cholesky, solve_triangular
    R = cholesky(H.toarray(), lower=False, overwrite_a=True, check_finite=False)
    return x[:, None] + solve_triangular(R, rng.standard_normal((len(x), n)), check_finite=False)


# ---------------------------------------------------------------- data assembly
def host_exposure(D, dmin, table=None):
    """Exposure L of each crater floor to craters >= dmin, km^2 per unit tau."""
    area = 2 * np.pi * R_MARS_KM ** 2 * (1 - np.cos(D / 2 / R_MARS_KM))
    L = area * np.maximum(pf_rel(dmin) - pf_rel(np.minimum(D, 362.0)), 0)
    if table is not None:
        ok = np.isfinite(table)
        L[ok] = table[ok]
    return L


def terrain_exposure(pix, pix_cell, cov, dmin, ncell):
    """Exposure of the terrain outside larger craters, per cell."""
    w = pf_rel(np.clip(cov, dmin, 362.0)) - pf_rel(362.0)
    return np.bincount(pix_cell, w, ncell) * (AREA_MARS / len(pix))
