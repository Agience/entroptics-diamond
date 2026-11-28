"""Section 6.3: the JT diamond as the negative control.

In JT gravity coupled to a massless scalar, the diamond's Hilbert space at a bounded clock is
L^2([0, l(D)]) (x) H_phi (arXiv:2611.34924, eq. 2.13c): the clock bound does not truncate the
matter.  So at a fixed diamond, refining the lattice must keep raising the entangled-mode count of
the matter across the cut; a gapped field at the same refinement must not.

The diamond is the interval A of l sites centred in a chain of N = 8 l sites (fixed ends), so the
geometry is fixed in units of l and l / a is the refinement.  The sample count scales with it,
n = aspect * l (argument; 256 and 512 are run), holding the aspect ratio l / n -- and so the detection edge -- fixed.  The read is the
framed one of section 6.1 (y = P_A^{1/2} phi_A, TW1 floor, false-alarm rate 0.05).  The massless field
is the JT matter; the gapped one holds m = 0.1 in lattice units, as in section 6.1.  Two disjoint seeds.
The read standardises each column, so the reference is the spiked-covariance edge on the correlation
matrix of y against its median eigenvalue b: #{k : rho_k / b - 1 > (l/n)^{1/2}}.
"""
from __future__ import annotations

import json
import sys

import numpy as np

from entroptics import null_providers
from free_field import entropy_bits, interval, read, sqrtm_psd, vacuum


def main(out_path, aspect):
    lengths = (16, 32, 64, 128, 256, 512)
    seeds = (11, 12)
    report = dict(lengths=lengths, seeds=seeds, aspect=aspect, rows=[])
    for kind in ("massless", "gapped"):
        for l in lengths:
            N, n = 8 * l, aspect * l
            m = 0.0 if kind == "massless" else 0.1
            X, P = vacuum(N, m)
            s = interval(N, l)
            XA, PA = X[s, s], P[s, s]
            R = sqrtm_psd(PA)
            C = R @ XA @ R
            nu = np.sqrt(np.clip(np.linalg.eigvalsh(C), 0.0, None))[::-1]
            if nu.min() < 0.5 - 1e-9:
                raise ValueError(f"uncertainty violated: min nu {nu.min()} at {kind} l={l}")
            d = np.sqrt(np.diag(C))
            rho = np.linalg.eigvalsh(C / np.outer(d, d))[::-1]
            ref = int(np.sum(rho / np.median(rho) - 1 > np.sqrt(l / n)))
            LA = np.linalg.cholesky(XA)
            row = dict(kind=kind, l=l, N=N, n=n, m=m, S_bits=entropy_bits(nu),
                       nu_top=[float(v) for v in nu[:8]],
                       rho_top=[float(v) for v in rho[:8]], bbp_ref=ref, K={})
            for seed in seeds:
                rng = np.random.default_rng(seed)
                y = (rng.standard_normal((n, l)) @ LA.T) @ R.T
                k, fl, _ = read(y, null_providers.mp, seed)
                row["K"][str(seed)] = dict(K=k, floor=fl)
                del y
            report["rows"].append(row)
            print(f"{kind:9s} l={l:<4} N={N:<5} n={n:<7} S={row['S_bits']:6.3f} ref={ref:<3} "
                  f"K={[v['K'] for v in row['K'].values()]}", flush=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], int(sys.argv[2])))
