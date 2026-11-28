# entroptics-diamond

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24620298.svg)](https://doi.org/10.5281/zenodo.24620298)

Paper: [research/PAPER.pdf](https://github.com/Agience/entroptics-diamond/blob/main/research/PAPER.pdf) (two-column; LaTeX source in [research/PAPER.tex](https://github.com/Agience/entroptics-diamond/blob/main/research/PAPER.tex), Markdown in [research/PAPER.md](https://github.com/Agience/entroptics-diamond/blob/main/research/PAPER.md)).

## The claim

A bound on a causal diamond's area
([Chandrasekaran, arXiv:2611.34924](https://arxiv.org/abs/2611.34924)) caps its Hilbert-space
dimension. It does not say how many
dimensions a computed state on the diamond occupies. That count is the number of singular values
of the cut's correlation matrix above a derived random-matrix floor: the Tracy–Widom edge for
exchangeable samples, or a null calibrated on signal-free blocks for ordered ones. It has no
cutoff and no fitted constant, and it carries a stated false-alarm rate.

On a 1+1-dimensional lattice scalar in its vacuum, the count without frame removal grows as
ℓ^0.89 (massless) and ℓ^0.87 (massive). With the frame removed, the massive count is 2 for every
interval length ℓ ≥ 8 on the reported seed, the number of boundary points of an interval; the
second seed, in parentheses, reads 1 at ℓ = 256:

| m | ℓ | S (bits) | reference | K raw | K framed |
|---|---|---|---|---|---|
| 0.1 | 8 | 1.075 | 2 | 2 | 2 |
| 0.1 | 32 | 1.111 | 2 | 7 | 2 |
| 0.1 | 128 | 1.111 | 2 | 23 | 2 |
| 0.1 | 256 | 1.111 | 2 | 43 (42) | 2 (1) |

Along a chain of cuts, all 96 links read as contractions; the largest operator norm is 0.99994.
The per-link channel count equals the exact count on 92 of the 96 links, and the other four
differ by one.

## Reproduce

The scripts need `numpy` and [Entroptics](https://github.com/Agience/entroptics)
(`pip install entroptics`). Each one writes the JSON the paper cites:

```
cd research/experiments
python free_field.py ../results/free_field.json
python refs.py ../results/refs.json
python chain.py ../results/chain.json
python jt.py ../results/jt-a256.json 256
python jt.py ../results/jt-a512.json 512
```

Seeds are fixed. `jt.py` and `refs.py` import from `free_field.py`, so run them from the
experiments directory.

## Citation

> Sessford, I. J. *Counting the effective dimension of finite causal diamonds against a null.*
> 2026. [doi:10.5281/zenodo.24620298](https://doi.org/10.5281/zenodo.24620298).

That is the concept DOI and it resolves to the newest deposit; each release also gets its own
version DOI, listed on the Zenodo record.
[`CITATION.cff`](https://github.com/Agience/entroptics-diamond/blob/main/CITATION.cff) carries the
machine-readable form, which GitHub's "Cite this repository" reads.

## Licence

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE).
