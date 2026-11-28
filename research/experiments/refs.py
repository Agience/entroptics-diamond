"""Section 6.1: the detection reference on the correlation matrix the read sees.

The read standardises each column of y = P_A^{1/2} phi_A, so its population matrix is the
correlation matrix of C = P_A^{1/2} X_A P_A^{1/2}.  The reference is the spiked-covariance edge on
that matrix against its median eigenvalue b: #{k : rho_k / b - 1 > (l/n)^{1/2}}.  Exact, no draws.
"""
from __future__ import annotations

import json
import sys

import numpy as np

from free_field import interval, sqrtm_psd, vacuum


def main(out_path):
    N, n = 1024, 8192
    rows = []
    for m in (0.0, 0.1):
        X, P = vacuum(N, m)
        for l in (8, 16, 32, 64, 128, 256):
            s = interval(N, l)
            R = sqrtm_psd(P[s, s])
            C = R @ X[s, s] @ R
            d = np.sqrt(np.diag(C))
            rho = np.linalg.eigvalsh(C / np.outer(d, d))[::-1]
            b = float(np.median(rho))
            ref = int(np.sum(rho / b - 1 > np.sqrt(l / n)))
            cov_ref = int(np.sum(4 * np.linalg.eigvalsh(C)[::-1] - 1 > np.sqrt(l / n)))
            rows.append(dict(m=m, l=l, ref_corr=ref, ref_cov=cov_ref, bulk=b,
                             rho_top=[float(v) for v in rho[:5]]))
            print(f"m={m:<4} l={l:<4} ref_corr={ref} ref_cov={cov_ref} bulk={b:.4f} "
                  f"rho/b-1 top4={np.round(rho[:4] / b - 1, 4)} edge={np.sqrt(l / n):.4f}", flush=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
