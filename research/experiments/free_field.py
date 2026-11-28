"""Section 6.1: the free-field interval, area against volume, frame on and off.

1+1-D lattice scalar on N sites with fixed ends, H = 1/2 sum pi^2 + 1/2 phi^T K phi.
Vacuum: X = <phi phi> = K^{-1/2}/2, P = <pi pi> = K^{1/2}/2.  On an interval A of l sites the
symplectic eigenvalues nu_k are the square roots of eig(X_A P_A); a product (unentangled)
state has nu_k = 1/2 for every k, so the frame is P_A^{1/2} X_A P_A^{1/2} = I/4.

For each l the script draws n vacuum samples phi_A ~ N(0, X_A) and reads K two ways:
  raw    -- phi_A as drawn (no frame removal);
  framed -- y = P_A^{1/2} phi_A, whose covariance is I/4 + (entangled excess), so the frame is
            the isotropic bulk the floor reads and K counts the entangled modes.
The reference count on the correlation matrix the read sees is computed by refs.py.  Floors: closed-form TW1 edge (rows are iid, so exchangeable)
and the exact permutation null.  Two disjoint seeds per configuration.
"""
from __future__ import annotations

import json
import sys

import numpy as np

from entroptics import null_providers
from entroptics.batch import resolved_batch


def vacuum(N, m):
    K = np.diag(np.full(N, 2.0 + m * m)) - np.eye(N, k=1) - np.eye(N, k=-1)
    w, U = np.linalg.eigh(K)
    if w.min() <= 0:
        raise ValueError(f"K not positive definite (min eig {w.min()})")
    X = (U * (0.5 / np.sqrt(w))) @ U.T
    P = (U * (0.5 * np.sqrt(w))) @ U.T
    return X, P


def sqrtm_psd(A):
    w, U = np.linalg.eigh(A)
    return (U * np.sqrt(np.clip(w, 0.0, None))) @ U.T


def interval(N, l):
    a = (N - l) // 2
    return slice(a, a + l)


def entropy_bits(nu):
    nu = nu[nu > 0.5 + 1e-12]
    return float(np.sum((nu + 0.5) * np.log2(nu + 0.5) - (nu - 0.5) * np.log2(nu - 0.5)))


def read(Y, null, seed):
    r = resolved_batch(Y[None], fold=False, null=null, seed=seed, device="cpu")
    return int(np.asarray(r.K_signal)[0]), float(np.asarray(r.noise_floor)[0]), \
        float(np.asarray(r.sigma_top)[0])


def main(out_path):
    N, n = 1024, 8192
    lengths = (8, 16, 32, 64, 128, 256)
    masses = (0.0, 0.1)
    seeds = (11, 12)
    floors = {"tw1": null_providers.mp, "perm": None}
    report = dict(N=N, n=n, lengths=lengths, masses=masses, seeds=seeds, rows=[])
    for m in masses:
        X, P = vacuum(N, m)
        for l in lengths:
            s = interval(N, l)
            XA, PA = X[s, s], P[s, s]
            R = sqrtm_psd(PA)
            C = R @ XA @ R
            nu = np.sqrt(np.clip(np.linalg.eigvalsh(C), 0.0, None))[::-1]
            if nu.min() < 0.5 - 1e-9:
                raise ValueError(f"uncertainty violated: min nu {nu.min()} at m={m} l={l}")
            excess = 4 * nu ** 2 - 1
            ref = int(np.sum(excess > np.sqrt(l / n)))
            LA = np.linalg.cholesky(XA)
            row = dict(m=m, l=l, S_bits=entropy_bits(nu), nu_top=[float(v) for v in nu[:6]],
                       bbp_ref=ref, reads={})
            for seed in seeds:
                rng = np.random.default_rng(seed)
                phi = rng.standard_normal((n, l)) @ LA.T
                y = phi @ R.T
                for fname, null in floors.items():
                    kr, fr, _ = read(phi, null, seed)
                    kf, ff, _ = read(y, null, seed)
                    row["reads"][f"{fname}/s{seed}"] = dict(K_raw=kr, K_framed=kf,
                                                            floor_raw=fr, floor_framed=ff)
            report["rows"].append(row)
            rd = row["reads"]
            print(f"m={m:<4} l={l:<4} S={row['S_bits']:6.3f} nu1={nu[0]:.4f} ref={ref:<3} "
                  + "  ".join(f"{k}:raw={v['K_raw']},fr={v['K_framed']}" for k, v in rd.items()),
                  flush=True)
    for m in masses:
        rows = [r for r in report["rows"] if r["m"] == m]
        L = np.log([r["l"] for r in rows])
        for key in ("K_raw", "K_framed"):
            for rk in rows[0]["reads"]:
                K = np.array([r["reads"][rk][key] for r in rows], dtype=float)
                ok = K > 0
                if ok.sum() >= 2:
                    slope = float(np.polyfit(L[ok], np.log(K[ok]), 1)[0])
                    report.setdefault("exponents", {})[f"m={m}/{key}/{rk}"] = slope
    for k, v in report.get("exponents", {}).items():
        print(f"exponent {k}: {v:+.3f}", flush=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
