"""Section 6.2: a chain of cuts on the free-field interval, read link by link.

The vacuum of the 1+1-D lattice scalar (N sites, fixed ends) has a Gaussian Wigner function with
covariance X (+) P, and the quadratic Hamiltonian moves it exactly:
  phi(t) = cos(W t) phi + W^{-1} sin(W t) pi,   W = K^{1/2}.
The cuts are the interval A (l sites) at times t_j = j tau, j = 0..J.  Link j is the pair
(phi_A(t_j), phi_A(t_{j+1})).  Its whitened transfer operator is
  T_j = C_jj^{-1/2} C_j,j+1 C_j+1,j+1^{-1/2},
whose singular values are the link's canonical correlations.

Per link the script reports the exact canonical correlations (from the covariances), the sample
ones from n draws, the operator norm of T_j, and the count of sample canonical correlations above
the Jacobi-ensemble Tracy-Widom edge (Johnstone 2008, core entroptics.experimental._edge) at
false-alarm rate 0.05.  Two disjoint seeds per configuration.
"""
from __future__ import annotations

import json
import sys

import numpy as np

from entroptics.experimental import _edge
from entroptics.null_providers import tw1_quantile

FAR = 0.05


def chain_ops(N, m):
    K = np.diag(np.full(N, 2.0 + m * m)) - np.eye(N, k=1) - np.eye(N, k=-1)
    w, U = np.linalg.eigh(K)
    if w.min() <= 0:
        raise ValueError(f"K not positive definite (min eig {w.min()})")
    om = np.sqrt(w)
    return U, om


def exact_cc(U, om, s, t1, t2):
    """Canonical correlations of phi_A(t1) against phi_A(t2) in the vacuum (symmetrised)."""
    Ua = U[s]
    def cov(a, b):
        return (Ua * (0.5 / om * np.cos(om * (a - b)))) @ Ua.T
    def isqrt(C):
        e, V = np.linalg.eigh(C)
        return (V / np.sqrt(e)) @ V.T
    T = isqrt(cov(t1, t1)) @ cov(t1, t2) @ isqrt(cov(t2, t2))
    return np.linalg.svd(T, compute_uv=False)


def sample_cc(A, B):
    A = A - A.mean(0)
    B = B - B.mean(0)
    Qa, _ = np.linalg.qr(A)
    Qb, _ = np.linalg.qr(B)
    return np.clip(np.linalg.svd(Qa.T @ Qb, compute_uv=False), 0.0, 1.0)


def main(out_path):
    N, n, J = 1024, 8192, 4
    lengths = (16, 64)
    taus = (0.5, 2.0, 8.0)
    masses = (0.0, 0.1)
    seeds = (11, 12)
    q = tw1_quantile(FAR)
    report = dict(N=N, n=n, J=J, far=FAR, rows=[])
    for m in masses:
        U, om = chain_ops(N, m)
        for l in lengths:
            a = (N - l) // 2
            s = slice(a, a + l)
            edge = _edge(l, n - 1 - l, l, q)
            for tau in taus:
                ex = exact_cc(U, om, s, 0.0, tau)
                row = dict(m=m, l=l, tau=tau, edge_rho2=edge, exact_rho=[float(v) for v in ex[:6]],
                           exact_above_edge=int(np.sum(ex ** 2 > edge)), seeds={})
                for seed in seeds:
                    rng = np.random.default_rng(seed)
                    z1 = rng.standard_normal((n, N))
                    z2 = rng.standard_normal((n, N))
                    c0 = z1 * np.sqrt(0.5 / om)                 # phi, in normal modes
                    s0 = z2 * np.sqrt(0.5 * om)                 # pi, in normal modes
                    cuts = []
                    for j in range(J + 1):
                        t = j * tau
                        modes = c0 * np.cos(om * t) + s0 * (np.sin(om * t) / om)
                        cuts.append(modes @ U[s].T)
                    links = []
                    for j in range(J):
                        rho = sample_cc(cuts[j], cuts[j + 1])
                        links.append(dict(norm=float(rho[0]), count=int(np.sum(rho ** 2 > edge)),
                                          rho=[float(v) for v in rho[:6]]))
                    row["seeds"][str(seed)] = links
                report["rows"].append(row)
                cs = {sd: [lk["count"] for lk in v] for sd, v in row["seeds"].items()}
                nm = max(lk["norm"] for v in row["seeds"].values() for lk in v)
                print(f"m={m:<4} l={l:<3} tau={tau:<4} edge={edge:.4f} exact_rho1={ex[0]:.4f} "
                      f"exact>edge={row['exact_above_edge']:<3} counts={cs} max_norm={nm:.6f}",
                      flush=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
