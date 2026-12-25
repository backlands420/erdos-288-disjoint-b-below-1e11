# Erdős #288: no new disjoint solution with b < 10^11

Erdős–Graham problem #288 asks whether only finitely many pairs of intervals I1, I2 have
Σ_{n∈I1} 1/n + Σ_{n∈I2} 1/n ∈ ℕ.

This repository extends our earlier finite-range result for the **disjoint** case
([erdos-288-disjoint-b-below-1e10](https://github.com/backlands420/erdos-288-disjoint-b-below-1e10))
by a factor of 10. Write the lower interval as [x+1, b] and the upper one as [c, d], with
0 ≤ x < b < c ≤ d and h = d−c+1. There is **no bound on c or d**.

**Result (computer-assisted).** For every b < 10^11 the only solutions are

| lower | upper | m |
|---|---|---|
| [1,3] | [6,6] | 2 |
| [2,3] | [6,6] | 1 |
| [3,6] | [20,20] | 1 |

Yuan and Gao proved this for b < 65,536 ([Zenodo 25552148](https://doi.org/10.5281/zenodo.25552148),
`manuscript/sixteenth-to-44.md`, §1 and §5). Our first repository reached b < 10^10. This one
reaches b < 10^11, about 1.5 million times Yuan–Gao's bound.

**Consequence.** Any further disjoint solution has b ≥ 10^11. By Yuan–Gao §3,
d > b³/(10 log b) for b ≥ 2^22, so it then also has d > 3.9·10^30.

Overlapping or coinciding intervals only give the four pairs supported on {1,2} (Davis,
solved-conjectures, "erdos-288-harmonic-intervals"). So the complete list of pairs with every
endpoint ≤ 3.9·10^30 is the 7 pairs that Balsa found with endpoints ≤ 10^4
([submission c4f1yq](https://erdosproblemaday.com/submission/c4f1yq)).

Finiteness in general is **not** claimed.

## Method

The lemmas (Yuan–Gao §1: h < b/2, x < b/2, one multiple y_p = p(k_p p − 1) in [c,d] for every
prime p ∈ (b/2, b], k_p strictly decreasing) and the two search steps are exactly those of the
first repository; its README states them in full. In short:

* **Step A (near-integers).** List every (b, x, m) with 0 < m − (H_b − H_x) ≤ H_b/C_b, where
  H_b = ⌊(b−1)/2⌋ and C_b = max(b+1, N_b(⌊b/2⌋+1)² − b − H_b + 1). Harmonic numbers are kept in
  fixed point with rigorous error bands.
* **Step B (prime alignment).** δ bounds c from above, hence k for one prime. For every such k,
  all y_p must fit in one window of length ≤ H_b. The 64 largest primes of (b/2, b] are tested.
  A rejection is always valid.

| | Program A (`src/e288s.cpp`) | Program B (`src/e288b.cpp`) |
|---|---|---|
| Arithmetic | floor, 2^120, 128-bit | ceil, 2^160, 192-bit |
| Primes | primesieve, block table of π | own segmented sieve, block table of π |
| Step B anchored at | largest prime of (b/2, b] | smallest prime of (b/2, b] |

**Change from the first repository.** Program A used to count the primes of (b0/2, b0] with
`primesieve::count_primes` at every chunk of 2^24 values of b. That is harmless below 10^10 but
quadratic in practice, so at 10^11 it would have cost about 40 CPU-hours. It now reads π from a
table of block counts (blocks of 2^24), built once in parallel. The step logic is unchanged. We
checked that the new version reproduces the old candidate lists exactly at 10^7 and 10^9.

## Results

| b range | candidates (b,x,m) | survivors after Step B |
|---|---:|---:|
| 30 ≤ b < 65,536 | 126 | 0 |
| 30 ≤ b < 10^10 | 590 | 0 |
| 30 ≤ b < 10^11 | 716 | 0 |

No candidate was ambiguous (δ within rounding error of 0), and none was rejected for needing
too many values of k.

**Checks.**
* Program A: 716 candidates, 0 survivors, Σ(kmax − kmin + 1) = 213,341,492,880 values of k tested
  in Step B. Full output `results/cS_1e11.txt`, log `results/runS_1e11.log` (5 h 55 min on 4 shared
  cores).
* The 590 candidates of A with b < 10^10 are, as a list, identical to the 590 of the first
  repository.
* Program B: 716 candidates, 0 survivors, 853,333,818,401 values of k tested in Step B (it anchors at the
  smallest prime, so its k-ranges are about 4 times longer). Full output `results/cB_1e11.txt`, log
  `results/runB_1e11.log` (4 h 17 min on 4 cores).
* Programs A and B produce identical candidate lists (b, x, m): 716 entries in
  `results/candidates_b_lt_1e11.txt`, SHA-256
  7a95e29ab27364b649e65138c8576894f0050400ad89b65951e505dc331f3286.

## Credits
Lemmas and the strategy of bounding b are Yuan and Gao's. The enumeration up to 10^4 is Balsa's.
The overlapping case is Davis's. Both programs and this write-up were made by Claude Opus
(Anthropic, via Claude Code).

## Second session (independent recheck, 25 Dec 2026)
Before publication a second Claude session, with its own script: checked that the SHA-256 of `results/candidates_b_lt_1e11.txt` is the one above; that the candidate lists in `cS_1e11.txt` and `cB_1e11.txt` are both exactly this list (716); that its 590 entries with b < 10^10 are identical to the list of the first repository; that for all 126 new candidates (b ≥ 10^10) m − (H_b − H_x), computed independently with 60-digit harmonic numbers, lies in (0, 1/b); and that the three solutions are exact. It did not re-run Step B or the lemmas. On 25 Dec 2026 the #288 page of erdosproblemaday.com had no other finite-range result beyond b < 10^10.
