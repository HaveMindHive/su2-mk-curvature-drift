> **This repository has moved.** It now lives at [HaveMindHive/perception-inversion/su2-mk-curvature-drift](https://github.com/HaveMindHive/perception-inversion/tree/main/su2-mk-curvature-drift), with its full history. This copy is archived and read-only.

# A certified uniform drift for the SU(2) Migdal-Kadanoff recursion: an invariant cone, entry into the Dobrushin region, and the U(1) contrast

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23816440.svg)](https://doi.org/10.5281/zenodo.23816440)

Paper: `paper.md` / `paper.pdf`. Author: Turaq Rayn-McLean. License: CC BY 4.0 (`LICENSE`).

Cite as: Turaq Rayn-McLean, *A certified uniform drift for the SU(2) Migdal-Kadanoff recursion*, preprint v1.0 (2026), doi:10.5281/zenodo.23816440.

## What is proven

This is about the four-dimensional SU(2) Migdal-Kadanoff (MK) recursion with block factor 2 (bond move
W -> W^4 / int W^4, then decimation c_n -> c_n^4), i.e. the hierarchical model in which it is exact, not about the Wilson
lattice measure. That MK iterates flow to strong coupling for SU(N) and U(N) is a theorem of Ito (PRL 55 (1985) 558)
and Mueller-Schiemann (CMP 97 (1985) 605; CMP 110 (1987) 261; LMP 15 (1988) 289, with a rate estimate). Added here:

- **Theorem 1 (cone form).** Let D_t be the plaquette weights that are nonincreasing in the rotation angle theta
  and for which W / K_t is nondecreasing in theta (K_t = SU(2) heat kernel). For every t0 >= 0.499584 and every
  W in D_t0, the MK iterates satisfy W_j in D_tj with 1/t_(j+1) <= 1/t_j - 0.02449 until t_j reaches
  t* = 3.3864, and after that they lie in D_T' with T' = 5.7046198, where Dobrushin's uniqueness condition for the
  single-plaquette link specification holds: 18 (sup W - inf W)/(sup W + inf W) <= 0.99811 < 1.
- **Corollary 2 (Wilson starts).** For every beta_W in (0, 3.67] the MK iterates of the Wilson weight
  exp(beta_W cos theta) satisfy that condition after at most max(0, ceil((beta_W/2 + 1/6 - 0.29529)/0.02449)) + 1
  steps (41 at beta_W = 2.2, 71 at beta_W = 3.67). The range is limited by 1/t <= 2.0017 and t >= 0.48828125.
  The constant 0.29529 is 1/t* = 0.2952965... rounded down, so the closed form can only overcount (checked against
  the exact count on a 10^-5 grid by `exit_condition.py`).
- The drift 0.0244 is what the 63-coupling ladder gives; 0.12 would need the decimation lemma on the continuum of
  couplings, which is not certified.
- The drift comes from the curvature factor theta / sin theta of SU(2) (the Weyl Jacobian). For U(1) this factor is
  absent and the one-step drift on Villain kernels is O(exp(-pi^2/(4u))/u^2), so no uniform per-step bound holds,
  although the U(1) MK flow also reaches strong coupling eventually (Ito; Mueller-Schiemann).

Every link is PROVEN on paper or CERTIFIED by rigorous interval arithmetic (table in Section 4 of the paper).

## What is NOT proven

- Nothing about the four-dimensional lattice Yang-Mills measure, confinement, or a mass gap. MK is Kadanoff's
  bond-moving approximation, an upper bound on the partition function, not the lattice theory.
- Nothing about the continuum theory. This is not a solution of, or a step claimed toward, the Clay Millennium
  problem.
- The transfer from MK to the exact measure is open. The paper gives a certified counterexample to the most natural
  transfer lemma (likelihood-ratio monotonicity of the twist ratio, "Lemma Y*") on the periodic 2^4 box.
- The qualitative fact that MK flows to strong coupling is old (Ito 1985; Mueller-Schiemann 1985-1988, including U(N)
  and all compact connected Lie groups, with a rate estimate). New here: the explicit cone, the certified uniform
  per-step drift, and the explicit Dobrushin entry. The Mueller-Schiemann papers were read only in abstract; if their
  rate estimate is already a uniform per-step bound on a comparable class, the novelty is the certified constants,
  the cone and the exit.
- No Dobrushin threshold for the Wilson coupling itself is used; the exit is Dobrushin's TV condition (Georgii,
  Gibbs Measures, Thm 8.7) applied to the MK output, with the total-variation distance sup_A |mu(A) - nu(A)|. It is a property
  of the MK iterate as a single-plaquette weight on Z^4, not a uniqueness statement about the hierarchical model's measure.
- Lemma Y* (the transfer lemma refuted in the paper) is our own candidate lemma, not a step of Tomboulis's argument.
  The U(1) no-go for group-blind comparison inequalities is Ito and Seiler's argument.

## Files

| file | role |
|---|---|
| `code/exit_condition.py` | exit lemma (ratio form) at T' = 5.7046198, ladder bookkeeping (drift, step bounds) |
| `code/bond_move_certificate.py` | certificate C1: K_t^4 / K_sigma(t) nondecreasing, 1/sigma = 4/t - 1/2 + 1/50, t in [0.48828125, 3.4034]; recomputed in full every run (no log needed) |
| `code/quadrant_lemma_middle.py` | certificate C2: quadrant lemma S1 on the 63 ladder rungs, middle theta range |
| `code/quadrant_lemma_endpoints.py` | certificates C3 (theta -> 0, all rungs) and C4 (theta -> pi, rungs k <= 37) |
| `code/quadrant_lemma_high_end.py` | certificate C5 (theta -> pi, rungs k = 38..48) |
| `code/mk_trajectories.py` | individual MK trajectories in interval arithmetic: SU(2) Wilson beta_W = 2.5 enters (Dob) after 9 steps; U(1) Wilson beta = 2, c_1 over 13 steps; U(1) float runs (paper Remark (a), Section 6) |
| `code/twist_counterexample.py` | counterexample to Lemma Y* on the periodic 2^4 box in exact rational arithmetic (paper Section 7) |
| `code/logs/*.jsonl` | certificate logs of the full production runs of C2 to C5 (one record per rung or per theta-block) |
| `code/verify.sh` | re-check everything from the logs plus from-scratch spot recomputations |

## Requirements

Python 3 (tested with 3.13.5), python-flint 0.9.0 (Arb), mpmath 1.3.0, NumPy 2.2.6, SciPy 1.16.3 (only for the float runs in `mk_trajectories.py`). `pip install python-flint==0.9.0 mpmath numpy scipy`.

## How to verify

```
cd code
sh verify.sh
```

`verify.sh` sets `CERT_CACHE` to a fresh empty directory, so no cached table or per-rung result is read back; every
spot check is a real recomputation. Steps:

1. `python3 exit_condition.py`: exit lemma, ladder numbers, and the Corollary 2 closed form against the exact count.
2. `python3 bond_move_certificate.py`: certificate C1 in full, its kill checks, and (numerics only, not part of the
   proof) float checks of S1 and of the score lemma.
3. `python3 quadrant_lemma_middle.py verify 6`: C2 log coverage on all 63 rungs (theta_L <= 0.0727,
   theta_R >= 3.0925, contiguous) and 6 randomly chosen theta-blocks re-certified from scratch.
4. `python3 quadrant_lemma_endpoints.py verify`: C3/C4 log checks (63/63 low ends, 52/52 high ends, overlap with C2),
   2 random low ends and 1 random high end re-certified from scratch.
5. `python3 quadrant_lemma_high_end.py verify` and `python3 quadrant_lemma_high_end.py spot 48`: C5 log check, and
   rung 48 (the smallest a, the hardest rung) recomputed from scratch and compared with the log.
6. `python3 mk_trajectories.py`: the individual SU(2) and U(1) trajectories quoted in Remark (a) and Section 6.
7. `python3 twist_counterexample.py`: the Lemma Y* counterexample, gap R(W1) - R(W2) >= 5.9996e-76.

Optional kill checks (independent 30-digit reference values, false strengthened targets that must be rejected,
overlaps): `python3 quadrant_lemma_middle.py kill`, `python3 quadrant_lemma_endpoints.py kill`,
`python3 quadrant_lemma_high_end.py kill`.

Regenerated by the scripts (not stored): all Arb tables, per-rung checkpoints, C1 entirely. Stored: the C2-C5 logs.
The full production runs (`run` modes) take hours: C2 about 4 h on 5 processes, C3/C4 about 3.3 h on 5 processes,
C5 about 7 minutes on 4 processes (2.5 to 3.5 minutes per rung).

### Verification run for this release (10-30-2026)

Run on 10-30-2026, 10:04-10:47 CDT, python 3.13.5, python-flint 0.9.0, mpmath 1.3.0, NumPy 2.2.6, macOS (Apple
silicon, 16 cores shared with 16 other niced jobs), `nice -n 10`, at most 3 verification processes at a time, each with
a fresh empty `CERT_CACHE`. Every step passed (exit code 0). Wall-clock times under that load:

| command | result | time |
|---|---|---|
| `exit_condition.py` | T_D in [5.70461982, 5.70461983]; rho(T') in [0.894925996616, 0.894925996616] > 17/19; 18 (1 - rho)/(1 + rho) <= 0.998103; drift >= 0.0244929; at most 41 / 71 steps (beta_W = 2.2 / 3.67) | 0.1 s |
| `bond_move_certificate.py` | C1 CERTIFIED on t in [0.48828125, 3.4034]: 6392 t-slabs, 1,496,246 boxes; side result T[L_a] >= 0 (232 slabs, 8660 boxes); kill checks pass, false targets rejected | 479 s |
| `quadrant_lemma_middle.py verify 6` | log: 3150 records, all 63 rungs covered on [theta_L, theta_R], theta_L <= 0.0727, theta_R >= 3.0925; 6 random blocks (N = 400) re-certified from scratch | 52 s |
| extra C2 re-certification (series cap 24) | rung 48 block 8 at N = 800 (16 theta-cells) and rung 42 block 48 at N = 1600 (32 theta-cells) re-certified from scratch | 183 s |
| `quadrant_lemma_endpoints.py verify` | log: low ends 63/63 ok, high ends 52/52 ok (rungs -14..37); low ends of rungs 43 and -11 and the high end of rung 12 re-certified from scratch | 304 s |
| `quadrant_lemma_high_end.py verify` | log: rungs 38..48 ok, no failing cell, overlap with C2 | 0.3 s |
| `quadrant_lemma_high_end.py spot 48` | rung 48 recomputed from scratch: 42,388 node cells, 0 failing, max remainder/corner 0.546 (log 0.546) | 201 s |
| `quadrant_lemma_middle.py kill` | K3 tables vs mpmath (12 points); identities; K1 8 node enclosures contain 30-digit quadrature; K2 false margin 0.01 rejected (23,532 cells), 0.003 passes | 1848 s |
| `quadrant_lemma_endpoints.py kill` | K1 node and box enclosures contain 30-digit values (both ends, both extreme rungs); K2 false targets rejected (low c = 0.03: 24 cells; high c = 1.3: 45/45 nodes); K3 overlaps on rungs 48, 0, -14 | 811 s |
| `quadrant_lemma_high_end.py kill` | K1a-K1d containment (B to 12.8-14.7 digits, F0, jets, h_ee, b_ee, node values); K2 c = 1.3 rejected on 42,388/42,388 cells, c = 0.5 fails on 112; K3 overlaps; K4 0 of 39,220 violations | 865 s |

Added after the final referee pass (10-30-2026, 11:12 CDT, same setup, `nice -n 10`, fresh `CERT_CACHE`); the other
steps above are unchanged and were not re-run:

| command | result | time |
|---|---|---|
| `exit_condition.py` | as above, plus: 1/t* = 0.295296520199 >= 0.29529; on beta_W = k/10^5 in (0, 3.67] the Corollary 2 closed form undercounts at 0 points (with 0.2953 it would at 70) | 3.4 s |
| `mk_trajectories.py` | SU(2) Wilson beta_W = 2.5: 18 sup abs(W - 1) < 1 after 9 MK steps (interval arithmetic, 120 digits); U(1) Wilson beta = 2: c_1 = 0.69777466, 0.76503961, 0.76781685, ..., [0.76799535, 0.76799535] after 13 steps; float: beta = 1.0 enters (Dob) after 1397 steps, beta = 1.2 and 2.0 not after 3000 | 7.4 s |
| `twist_counterexample.py` | enclosure contains the exact 2 x 2 torus values; 2^4 box: 4 odd cycles of size 4, all flat sheets; R(W1) - R(W2) >= 5.9996e-76 | 0.2 s |

Not re-run here (hours): the full production runs of C2, C3/C4 and C5. Their coverage is checked from the logs and
sampled from scratch as above.

## Known issues and disclosures

- The exit step originally used sup|W - 1| <= K_T(0) - 1 with T_D recorded as at most 5.7046198. The true root of
  K_T(0) - 1 = 1/18 is T_D = 5.70461983 (certified), slightly above the ladder end, so that bound misses by 2e-8.
  The ratio form of the exit lemma (paper, Lemma 4.7) holds with margin 1.9e-3 and needs no recomputation.
- The production run of C2 used python-flint's default series length 10, which drops Taylor terms of degree 10 and
  11 in one table used only in second-derivative bounds (at most 1.1e-14 relative, far below the slack). The code
  here sets the series length to 24; the endpoint certificates always ran with 24.
- C1 uses mpmath interval arithmetic plus float64 with an a-priori rounding inflation, not Arb.
- Floating point warning: the character series of K_a cancels catastrophically near theta = pi for small a (about
  theta^2/(2 a ln 10) digits lost, all of double precision at a = 0.13). The scripts evaluate K_a from the image
  (Gaussian) sum or the Jacobi product form; do the same in any re-implementation.

## How this was made

The research and the certificates were produced with Claude (Anthropic) as a research assistant under the author's
direction. Judgments and claims are the author's.
