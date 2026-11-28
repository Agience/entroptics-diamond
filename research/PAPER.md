# Counting the effective dimension of finite causal diamonds against a null

Ikailo John Sessford, Ikailo Inc. (ORCID 0009-0002-0150-4027)

*Pre-print. November 2026.*

## Abstract

In four dimensions a macroscopic causal diamond of bounded size has a finite-dimensional Hilbert space, its boundary observables generate a type I factor, and its area operator obeys P A P ≤ 4πℓ²/(1−ε)² [Chandrasekaran 2026, eq. 5.21d]. The bound caps the dimension; it does not say how many dimensions a given computed state on the diamond actually occupies. This note supplies that count. From numerical states on a cut, the effective dimension is the number of singular values of the cut's correlation matrix above a derived random-matrix floor: the Tracy–Widom edge for exchangeable samples, or a null calibrated on signal-free blocks of the same region for ordered ones. The count has no cutoff, tolerance or fitted constant, and carries a stated false-alarm rate. Three further tests follow from the same read and are computed: frame removal before counting, an area-against-volume sweep, and bounded composition along a chain of cuts. A fourth, gluing as matched-frame correlation, is stated and not computed.

## 1. The question the bound leaves open

The construction in [Chandrasekaran 2026] builds the diamond's algebra from data on its null boundary, glues diamonds through the entangling product when boundary charges cancel and corner areas match, and bounds every sum over states on a cut by Cauchy–Schwarz (eq. 4.29). In four dimensions shear ties the clock reading to gravitational radiation, so a bound on the clock also restricts the radiative states. The diamond's Hilbert space is then finite-dimensional, and the area bounds the state count (section 5). In JT gravity it is not: a diamond of bounded size admits infinitely many orthogonal states with identical clock probabilities, and $H_D \simeq L^2([0, \ell(D)], du^*) \otimes H_\phi$ (eq. 2.13c).

A numerical state on a lattice or mode-truncated diamond has a spectrum with no gap between "used" and "unused" directions: small singular values come from finite sampling as much as from physics. Any cutoff placed by hand sets the answer. The count needs a floor that the data's own sampling noise determines.

## 2. The read

Let X be an n × p matrix of samples on a cut: n draws (configurations, time slices or ensemble members) of p cut observables. After the frame removal in section 3, form the singular values $\sigma_1 \ge \dots \ge \sigma_{\min(n,p)}$ of X.

- Exchangeable rows. Under the null of no shared structure, the largest singular value of a white n × p matrix sits at the Marchenko–Pastur edge with Tracy–Widom (TW1) fluctuations at finite size. The floor is the TW1 quantile at the chosen false-alarm rate, evaluated exactly rather than by asymptotic approximation. The noise scale is estimated from the data.
- Ordered rows. Time series and other ordered draws are not exchangeable, and a null that re-pairs rows is then too permissive. On independent autoregressive records of 125 rows and 16 channels, the level it delivers is 0.190 at a lag-one row correlation of 0.60 and 0.757 at 0.99, against a nominal 0.05 [Sessford 2026c, section 6.1]. The floor is then calibrated on a signal-free window of the same region instead. The window is cut into blocks with the row count of the screen, and the floor is the exact rank of the screen's top mode among the blocks' top modes. This assumes no exchangeability.

The effective dimension is K = #{k : σₖ > floor}. K is a measurement with a false-alarm rate, not a parameter. The implementation is the Entroptics library [Sessford 2026], which provides both floors (`null_providers.mp` and `null_providers.self_calibrating_null`).

## 3. Remove the frame before counting

The paper dresses edge modes to a corner frame before counting them. The numerical counterpart is to remove every frame term (identity offsets, global phases, means) before computing the floor. A frame term contributes to every row at once. It shifts the whole distribution of row energies that the noise estimate reads, so it inflates the floor rather than adding one mode above it.

The worked example comes from transformer weight matrices. An added αI term raised the floor by more than 2× on eight of ten models and by up to 4.8×, and the real modes between the two floors were lost [Sessford 2026b, abstract and section 1.2]. A global phase left in complex data moves the leading mode in the same way. For diamonds, the prescription is: express the cut observables in the corner frame, subtract the frame-fixed part, then count.

## 4. Area against volume

The paper's bound ties the state count to the boundary area. Sweeping K against the diamond's size tests this directly:

- K growing with the corner area is boundary scaling, as the bound predicts.
- K growing with the enclosed volume means the bound is not saturated by the computed state, or the state is not in the regime the bound assumes.
- Departures localize where focusing produces caustics and the boundary stops being a clean surface.

One sweep per model gives the scaling exponent, with its spread from the null.

## 5. Bounded composition and gluing

Bounded composition. Eq. 4.29 bounds each sum over states on a cut. For a chain of cuts, the whitened transfer operator between neighbouring cuts (canonical-correlation form) is then a contraction: every singular value lies in [0, 1]. On data, the canonical correlations of each link are read against the Jacobi-ensemble Tracy–Widom edge, the null for canonical correlations of independent blocks. The test checks two things. Every operator norm in the chain is at most 1, and the count of above-floor canonical correlations per link is the number of channels the link carries.

Gluing. Two diamonds glue when their frames match on the shared corner. Numerically, take each side's above-floor subspace on the shared cut and compute the principal angles between the two subspaces. This costs one SVD of the product of two K-column bases. The glue holds when the angles clear the permutation null at the stated level. A coarser check is that the shared cut's total signal energy, measured from each side, agrees within the null's spread. Section 6 does not run this test.

## 6. Worked cases

1. JT gravity, the negative control. A bounded clock does not truncate the matter (eq. 2.13c), so at a fixed diamond the matter count must keep rising under refinement, while a gapped field must hold. Computed; see section 6.3.
2. Truncated free-field diamond. A lattice scalar field restricted to a diamond, swept in size, for the area-against-volume test of section 4 and the frame-removal comparison of section 3. Computed; see section 6.1.
3. Chain of cuts on the free-field diamond, for the contraction test of section 5. Computed; see section 6.2.

The free-field sweep reports raw and framed counts and the size exponents; the chain reports canonical-correlation counts and contraction norms; the JT control reports framed counts under refinement. All run on two disjoint fixed seeds at false-alarm rate 0.05. The exponents are from one sweep per model and carry no null spread. Scripts and per-run outputs are in the repository [Sessford 2026d].

### 6.1 Free field on an interval

The field is a 1+1-dimensional lattice scalar on N = 1024 sites with fixed ends, H = ½Σπ² + ½φᵀKφ, in its vacuum, $X = \langle\phi\phi\rangle = K^{-1/2}/2$ and $P = \langle\pi\pi\rangle = K^{1/2}/2$. The cut is a centred interval A of ℓ sites, the domain of dependence of a diamond on the time-zero slice. The symplectic eigenvalues νₖ of the restricted state are the square roots of the eigenvalues of $P_A^{1/2} X_A P_A^{1/2}$. An unentangled state has every νₖ = ½, so the frame is I/4.

Each configuration draws n = 8192 vacuum samples $\phi_A \sim N(0, X_A)$ and reads K two ways:

- raw: $\phi_A$ as drawn, with no frame removal;
- framed: $y = P_A^{1/2} \phi_A$, with covariance I/4 plus the entangled excess. The frame is then the isotropic bulk that the floor reads as noise, and K counts the entangled modes.

The read standardises each column, so it sees the correlation matrix ρ of y. The reference is the spiked-covariance detection edge on ρ at the same n and ℓ, #{k : ρₖ/b − 1 > $(\ell/n)^{1/2}$}, with b the median eigenvalue of ρ. Both floors were run at false-alarm rate 0.05: the closed-form TW1 edge, since the draws are independent, and the exact permutation null. They gave the same K in every one of the 48 reads. The table lists seed 11, with seed 12 (disjoint draws) where it differs.

| m | ℓ | S (bits) | ν₁ | reference | K raw | K framed |
|---|---|---|---|---|---|---|
| 0 | 8 | 2.024 | 1.0979 | 3 | 1 | 1 |
| 0 | 16 | 2.257 | 1.1169 | 2 | 2 | 1 |
| 0 | 32 | 2.474 | 1.1185 | 2 | 4 | 2 |
| 0 | 64 | 2.668 | 1.1033 | 2 | 7 | 2 |
| 0 | 128 | 2.826 | 1.0715 | 2 | 12 | 2 |
| 0 | 256 | 2.918 | 1.0223 | 2 | 23 (22) | 2 |
| 0.1 | 8 | 1.075 | 0.6532 | 2 | 2 | 2 |
| 0.1 | 16 | 1.106 | 0.6311 | 2 | 4 | 2 |
| 0.1 | 32 | 1.111 | 0.6197 | 2 | 7 | 2 |
| 0.1 | 64 | 1.111 | 0.6176 | 2 | 13 (12) | 2 |
| 0.1 | 128 | 1.111 | 0.6176 | 2 | 23 | 2 |
| 0.1 | 256 | 1.111 | 0.6176 | 2 | 43 (42) | 2 (1) |

Without frame removal, K scales as ℓ^0.89 (massless) and ℓ^0.87 (massive): the count tracks the volume. With the frame removed, the massive count is 2 for every ℓ ≥ 8, which is the number of boundary points of an interval. That is the 1+1-dimensional area law, and S saturates at 1.111 bits alongside it. The massless count grows from 1 to 2 while S grows logarithmically, by 0.894 bits over a factor of 32 in ℓ. The framed count equals the reference for every ℓ ≥ 32 and never exceeds it. At massless ℓ ≤ 16 it falls below: the leading mode carries 37% (ℓ = 8) and 22% (ℓ = 16) of the interval's cell energy, and the floor's noise scale, the mean cell energy, includes that share, so the floor sits above the second mode. The one seed disagreement among the framed counts is at m = 0.1, ℓ = 256, where the two boundary modes are near-degenerate and $(\ell/n)^{1/2}$ is largest.

Script and per-read output: `research/experiments/free_field.py`, `research/results/free_field.json`; reference: `research/experiments/refs.py`, `research/results/refs.json`.

### 6.2 Chain of cuts

The vacuum of section 6.1 has a Gaussian Wigner function with covariance X ⊕ P, and the quadratic Hamiltonian moves it exactly: φ(t) = cos(Ωt)φ + Ω⁻¹sin(Ωt)π, with $\Omega = K^{1/2}$. The cuts are the interval A at times $t_j = j\tau$, for j = 0, …, 4. Link j is the pair $(\phi_A(t_j), \phi_A(t_{j+1}))$. Its whitened transfer operator $T_j = C_{jj}^{-1/2} C_{j,j+1} C_{j+1,j+1}^{-1/2}$ has the link's canonical correlations as its singular values. The whitening is the canonical form itself, so each side's frame is removed by construction.

Each configuration draws n = 8192 samples from the Wigner function. Per link it reads the sample canonical correlations against the Jacobi-ensemble Tracy–Widom edge at false-alarm rate 0.05, and compares the count with the number of exact canonical correlations (from the covariances) above the same edge. The configurations are ℓ ∈ {16, 64}, τ ∈ {0.5, 2, 8} and m ∈ {0, 0.1}, with four links each and two disjoint seeds: 96 links.

| m | ℓ | τ | ρ²-edge | exact ρ₁ | exact above edge | counts per link (seed 11; seed 12) |
|---|---|---|---|---|---|---|
| 0 | 16 | 0.5 | 0.0083 | 0.9993 | 16 | 16 16 16 16; 16 16 16 16 |
| 0 | 16 | 2 | 0.0083 | 0.9898 | 15 | 15 15 15 15; 15 15 15 15 |
| 0 | 16 | 8 | 0.0083 | 0.9752 | 16 | 16 16 16 16; 16 16 16 16 |
| 0 | 64 | 0.5 | 0.0320 | 0.9999 | 64 | 64 64 64 64; 64 64 64 64 |
| 0 | 64 | 2 | 0.0320 | 0.9990 | 60 | 60 60 60 60; 60 60 60 60 |
| 0 | 64 | 8 | 0.0320 | 0.9975 | 58 | 58 59 57 58; 58 58 58 59 |
| 0.1 | 16 | 0.5 | 0.0083 | 0.9965 | 16 | 16 16 16 16; 16 16 16 16 |
| 0.1 | 16 | 2 | 0.0083 | 0.9778 | 15 | 15 15 15 15; 15 15 15 15 |
| 0.1 | 16 | 8 | 0.0083 | 0.9753 | 15 | 15 15 15 15; 15 15 15 15 |
| 0.1 | 64 | 0.5 | 0.0320 | 0.9985 | 64 | 64 64 64 64; 64 64 64 64 |
| 0.1 | 64 | 2 | 0.0320 | 0.9983 | 60 | 60 60 60 60; 60 59 60 60 |
| 0.1 | 64 | 8 | 0.0320 | 0.9975 | 58 | 58 58 58 58; 58 58 58 58 |

Every link is a contraction: the largest sample operator norm over the 96 links is 0.99994. The per-link count equals the exact count above the edge on 92 of the 96 links, and the other four differ by one. Because the vacuum is stationary, the count is the same along the chain to within that one channel. A link carries nearly every mode of the interval: ℓ minus the count is 0 to 1 at ℓ = 16 and 0 to 6 at ℓ = 64.

Script and per-link output: `research/experiments/chain.py`, `research/results/chain.json`.

### 6.3 JT matter under refinement

In JT gravity $H_D \simeq L^2([0, \ell(D)], du^*) \otimes H_\phi$ (eq. 2.13c): the clock factor is bounded by the diamond's size, and the matter factor $H_\phi$ is the full Fock space of a massless scalar. Bounding the clock leaves the matter count unbounded. The control holds the diamond fixed and refines the lattice under it. The interval A has ℓ sites, centred in N = 8ℓ sites with fixed ends, so ℓ is the refinement in units of the diamond. The sample count is n = cℓ, which fixes the detection edge $(\ell/n)^{1/2} = c^{-1/2}$. The read is the framed read of section 6.1 with the TW1 floor at false-alarm rate 0.05, on two disjoint seeds, for the massless field (the JT matter) and for a field gapped in lattice units (m = 0.1).

| field | ℓ | S (bits) | reference | K, c = 256 | K, c = 512 |
|---|---|---|---|---|---|
| massless | 16 | 1.828 | 2 | 2 | 2 |
| massless | 32 | 2.160 | 2 | 2 | 2 |
| massless | 64 | 2.493 | 2 | 2 | 2 |
| massless | 128 | 2.826 | 2 | 2 | 2 |
| massless | 256 | 3.159 | 2 | 2 | 2 |
| massless | 512 | 3.492 | 3 | 2 | 3 |
| gapped | 16–512 | 1.106–1.111 | 2 | 2 | 2 |

The reference is the same at both c for every row. Both seeds agree on every read. The massless entropy grows by 0.333 bits per doubling of ℓ, the (1/3)log₂ ℓ of a two-endpoint interval, and a third entangled mode clears the edge at ℓ = 512. At c = 512 the read counts it. At c = 256 its correlation excess, 0.076, is 0.014 above the edge, and the read misses it by the floor's margin: the noise scale is the mean cell energy, which includes the two leading modes. The gapped count is 2 at every refinement, with S saturated. The count separates the two fields under refinement, as eq. 2.13c requires.

Script and per-read output: `research/experiments/jt.py`, `research/results/jt-a256.json`, `research/results/jt-a512.json`.

## 7. Conclusion and scope

This note defines a count of the detectable modes on a cut, with a stated false-alarm rate, and computes it on a free Gaussian scalar in 1+1 dimensions. Frame removal changes what the count measures. The raw count grows with interval length, as ℓ^0.89 (massless) and ℓ^0.87 (massive). The framed count of the gapped field is 2, the number of boundary points, at every length on seed 11; seed 12 reads 1 at ℓ = 256. Along a chain of cuts every link is a contraction, and the per-link count equals the exact count above the edge on 92 of 96 links, with the other four off by one. Under refinement at fixed diamond size, the massless count gains a third mode at ℓ = 512 (c = 512), while the gapped count stays at 2.

The Gaussian states are calibration targets. Their spectrum is known exactly, so the read is checked against the exact modes above its own detection edge at the given sample size. The computations do not simulate gravitational degrees of freedom and do not derive the finite-dimensional Hilbert space; that result is [Chandrasekaran 2026]'s, and this note supplies a way to measure it on computed states. The next steps are interacting states and the gluing test of section 5.

## References

- Chandrasekaran, Venkatesa. An algebraic quantization of gravity from the null cone. arXiv:2611.34924 (2026).
- Sessford, Ikailo John. Entroptics: reading a 2-D signal as a finite optical aperture at its own entropy-matched resolution. Ikailo Inc., 2026. v0.2.12, doi:10.5281/zenodo.21273400.
- [2026b] Sessford, Ikailo John. The identity component of a Jacobian lens inflates the noise floor computed from it. Ikailo Inc., 2026. v0.1.4, doi:10.5281/zenodo.22293929.
- [2026c] Sessford, Ikailo John. Inference without trained weights. Ikailo Inc., 2026. v0.1.0, doi:10.5281/zenodo.24143174.
- [2026d] Sessford, Ikailo John. entroptics-diamond: scripts and outputs for this note. Ikailo Inc., 2026. v0.1.1, doi:10.5281/zenodo.24620298. https://github.com/Agience/entroptics-diamond.
- Tracy, C. A. and Widom, H. On orthogonal and symplectic matrix ensembles. Comm. Math. Phys. 177 (1996) 727–754.
- Johnstone, I. M. Multivariate analysis and Jacobi ensembles: largest eigenvalue, Tracy–Widom limits and rates of convergence. Ann. Statist. 36 (2008) 2638–2716.
