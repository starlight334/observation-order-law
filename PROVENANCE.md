The paper is archived at https://doi.org/10.5281/zenodo.24822073 (CC BY 4.0, v1.1.0, published 2026-12-04). The first version, https://doi.org/10.5281/zenodo.24782905, is v1.0.0; the concept DOI is https://doi.org/10.5281/zenodo.24782904.

﻿# Provenance

Every number quoted in the manuscript and in this repository traces to a signed
receipt in the workspace ledger. This file records the mapping.

The ledger is an append-only, Ed25519-signed record. Each receipt contains the
command that was run, the SHA-256 of every input and output file **re-read from
disk after the command finished**, the exit code, and a stdout digest. A number
may only be quoted if it appears literally in the output file named by its receipt.

## Receipts underlying this release

| ID | What it covers | Exit code |
|---|---|---|
| `seal_2148a7508e84` | Seal of the seven verification scripts (37 519 bytes) | — |
| `run_017c7675f4e6` | `v01_fibre.py` — fibre geometry, parity closed form, dimension formula | 0 |
| `run_bfd9e289570f` | `v04_parity.py` — parity family, efficiency ratio, noise collapse | 0 |
| `seal_9b94d34cd258` | Seal of `v34_paper_figures.py` with `common.py` and `simplex.py` (16 932 bytes) | — |
| `run_9f636a3c193c` | `v34_paper_figures.py` — both figures, widths by LP, uniform law, efficiency ratio | 0 |
| `seal_27fe97d803d0` | Seal of `v35_real_data.py` (4 379 bytes) | — |
| `run_974d0f16d269` | `v35_real_data.py` — the empirical section, from the sealed prediction cache | 0 |
| `claim_dc5d4888f830` | The `v01` conclusions | — |
| `claim_418b218d59a9` | The `v04` conclusions | — |
| `claim_7c78b6f6f1e9` | The numbers of Section 6 and Section 9 (Figure 1, uniform law, efficiency ratio) | — |
| `claim_1964c07011eb` | The numbers of Section 10 (three real data sets) | — |
| `seal_2954119ac357` | Seal of `v47_uniform_and_geometry.py` (6 472 bytes) | — |
| `run_df59db435061` | `v47` — uniformity of the local bound, and a channel whose image is not a face | 0 |
| `claim_3da42668e98b` | The numbers of Theorem 11 and of Section 12 (geometry) | — |
| `seal_64378ee7e1e9` | Seal of `v48_poisson_minimax.py` (4 713 bytes) | — |
| `run_812500d56877` | `v48` — the bracket for the Poisson minimax problem | 0 |
| `claim_1504116b9baa` | The numbers of Theorem 12 | — |
| `seal_24bd62ee1151` | Seal of `v49b_eta_unknown.py` (5 308 bytes) | — |
| `run_1542b2b7bf7a` | `v49b` — the second-layer variance and its crossover point | 0 |
| `claim_50322c79f419` | The numbers of Theorem 13 | — |
| `seal_8f97244f80c5` | Seal of `v50c_corollary_and_controls.py` (7 234 bytes) | — |
| `run_df77226b90f2` | `v50c` — boundary of the additive rule, and two negative controls | 0 |
| `claim_4e1db5b71af4` | The boundary numbers of Section 13 and the measured exponents of Theorem 13 | — |

| `seal_edf40e7975ac` | Seal of `v51_feasible_eta.py` (5 900 bytes) | — |
| `run_02288da5e3e4` | `v51` — what the rate axis does and does not mean; admissibility of the assumed rate | 0 |
| `claim_5280fc16d6d7` | The admissibility numbers of Theorem 13 | — |
Result files: `verify/out/v01.json`, `verify/out/v04.json`,
`verify/out/v34.json`, `verify/out/v35.json`, `verify/extra/out/v47.json`,
`verify/extra/out/v48.json`, `verify/extra/out/v49b.json`,
`verify/extra/out/v50c.json`.


## Receipts for Section 15

The sample-size study was built in eight passes. Each pass has its own sealed
source, signed run and numeric claim; the four that were falsified by the data
are recorded as such in the verification reports and are not quoted.

| ID | What it covers | Exit code |
|---|---|---|
| `run_e64e5a877d4b` | `v66_real_gap.py` - same-training checkpoints, orders one and two | 0 |
| `claim_f2ae4978a100` | The `v66` numbers | - |
| `run_346c74db8d8a` | `v67_cross_arch.py` - four architectures, three medical caches, 33 subsets | 0 |
| `claim_3be06aefbfdf` | The `v67` numbers | - |
| `run_94dc96515fd5` | `v68_big_cohort.py` - 17 778 cases, seven members built from cached features | 0 |
| `claim_8b544a77414a` | The `v68` numbers | - |
| `run_47e7f88a750e` | `v69_independent_family.py` - twelve independently trained members, three cohorts | 0 |
| `claim_506dab7673fb` | The `v69` numbers | - |
| `run_ab5e2ae116b6` | `v70_bootstrap_vs_sharp.py` - four members, sharp versus bootstrap versus independence | 0 |
| `claim_6845341090fe` | The `v70` numbers | - |
| `run_77ed895265a6` | `v71_six_members.py` - the same comparison with six members | 0 |
| `claim_a03818cb83a3` | The `v71` numbers | - |
| `run_1f48e23fd891` | `v72b_difference.py` - the difference target between two candidate members | 0 |
| `run_7b8a64837666` | `v73_sample_size.py` - sharp width against the Wilson width, four sample sizes | 0 |
| `claim_f20390833d64` | The `v73` numbers | - |
| `seal_2fdea02cbf0c` | Seal of `v74d_medical_sweep.py` and `v74_figure.py` (9 805 bytes) | - |
| `run_33a3b0614b0a` | `v74d_medical_sweep.py` - the same sweep on the three medical cohorts | 0 |
| `claim_7287a969a603` | The `v74d` numbers, which are the numbers of Table 3 on the medical side | - |

The `v72b` claim is recorded in `验证报告_v70.md` section 8 of the verification
notes; its receipt is the row above.

## Checks that were falsified

Three assertions were tested and rejected before the fourth pass stood:

- the sharp width is flat in the sample size - false on the medical cohorts,
  where it climbs from 0.004667 to 0.007493;
- small samples understate the gap - false on the smallest collection, where the
  n equal to 500 mean sits above the population value;
- the distance from the population width shrinks - false, because that distance
  is one noisy number; the mean absolute error over repeats is what shrinks.

## Check counts

- `v01_fibre.py` and `v04_parity.py`: 126 checks, 63 each. All pass.
- `v34_paper_figures.py`: 10 checks. All pass.
- `v35_real_data.py`: 12 checks. All pass.
- `v47_uniform_and_geometry.py`: 10 checks. All pass.
- `v48_poisson_minimax.py`: 3 checks. All pass.
- `v49b_eta_unknown.py`: 11 checks. All pass.
- `v51_feasible_eta.py`: 9 checks. All pass.
- `v50c_corollary_and_controls.py`: 10 checks. All pass.

Total: 191 checks, all passing at the time of release.

Two earlier drafts of the last script produced failed runs. They are recorded as
`run_ce6ddfe824d6` and `run_04db236e0a0d` in the ledger and are not cited
anywhere. The first had a wrong index for the marginal expectation, the second
used a uniform observed distribution, for which the derivative of the target with
respect to the noise rate vanishes identically. `v50c` fixes both.

The itemised list, including the checks that were first written wrongly and then
corrected, is in the JSON files under `verify/out/`.

## Inputs to the empirical section

`v35_real_data.py` reads three sealed prediction caches, each containing the
per-case predictions of four public models on one image set:

- `PathMNIST-7k` — 7 180 cases
- `CRC-VAL-7k` — 7 180 cases
- `NCT-CRC-9k` — 9 000 cases

The models are a physics-based baseline, ResNet-18, CTransPath and Phikon. The
caches were sealed under `seal_474792d96816` before being read. No patient
identifiers, slide identifiers or clinical outcomes are present in them, and none
of the empirical statements in the manuscript is a clinical claim.

## Two results that the harness pinned down

1. **Fibre dimension.** Measured `m = 4`: `r = 0,1,2,3 → 15, 11, 5, 1`;
   `m = 3` → `7, 4, 1`; `m = 5` → `31, 26, 16, 6, 1`. The formula is
   `2^m − Σ_{k≤r} C(m,k)`.

2. **Attainment condition for the width bound.** `min_even + min_odd ≤ 2^{1−m}`
   is attained if and only if each parity class is internally constant. The
   uniform distribution is sufficient but not necessary;
   `p(00) = p(11) = 1/2` is the `m = 2` counterexample.

Both are stated in the manuscript.

## What is not covered

- No receipt is claimed for any statement that is a proof rather than a
  measurement. Proofs are checked by reading, not by receipts.
- The dynamic extension (Theorem 5) is **not** exercised on real data. The
  manuscript says so.
- The Chinese teaching monograph that the article was derived from is not
  redistributed here; the article is `paper/manuscript.md`.
- No clinical data, patient records, or medical claims are involved anywhere in
  this repository.

## Reproducing

```bash
cd verify
python v01_fibre.py
python v04_parity.py
python v34_paper_figures.py
```

`v35_real_data.py` reads the three prediction caches in `data/`, which are
included so that the empirical section can be rerun without third-party access.

Requires Python 3.9+ and numpy. `scipy` is deliberately not used: the linear
programs are solved by the bundled two-phase simplex in `simplex.py`, so the
verification has no dependency that could silently change its answers. Figures are
drawn with Pillow, not matplotlib, for the same reason.

## Two kinds of number that look unbacked but are not

A checker that scans every numeral will flag three classes that are not data claims.

Settings. Sample sizes such as n equal to 4000 and mv equal to 200 are inputs written into the script, not outputs. They are visible in the source of `v61_second_order_criterion.py`.

Derived ratios. Percentages such as 22.5 and 30.1 are computed from two literals quoted in the same sentence (0.001480 against 0.001909, and 0.001761 against 0.002520). The arithmetic is checked and reported as clean; the percentage itself never appears in a JSON file.

Structural counts. The number of theorem labels, the cell count of the companion preprint, and the digits inside the correspondence address are not measurements.

Everything else in the manuscript resolves to a literal in `verify/out/` or `verify/extra/out/`.

## Table names in the manuscript

The manuscript uses descriptive labels; the files carry version tags.

| Label | File |
|---|---|
| fibre | `verify/v01_fibre.py` |
| parity | `verify/v04_parity.py` |
| figures | `verify/v34_paper_figures.py` |
| caches | `verify/v35_real_data.py` |
| uniformity | `verify/extra/v47_uniform_and_geometry.py` |
| poisson bracket | `verify/extra/v48_poisson_minimax.py` |
| crossover | `verify/extra/v49b_eta_unknown.py` |
| additive boundary | `verify/extra/v50c_corollary_and_controls.py` |
| sharp constant | `verify/extra/v42_lan_sharp.py` |
| rank-deficient channel | `verify/extra/v45b_singular_fixed.py` |
| ratio target | `verify/extra/v46b_ratio_fixed.py` |
| admissibility | `verify/extra/v51_feasible_eta.py` |
| second order | `verify/extra/v61_second_order_criterion.py` |

## Receipts for the Poisson constant

| Result | Sealed source | Signed run | Claim |
|---|---|---|---|
| Finite-cap brackets for V(M) and the shape of the least favourable prior | `seal_049e1ddcc537` | `run_93820f2872c9` | `claim_1bdcd8d022a9` |
| Local expansion of the plug-in risk, E abs(N - theta) = sqrt(2 theta / pi)(1 + o(1)) | `seal_049e1ddcc537` | `run_1f2f535628e3` | `claim_94e663eba8e2` |

## Receipts for the two-point test in section 9

| Result | Sealed source | Signed run | Claim |
|---|---|---|---|
| Deleting the cap atom, and both end atoms, from the least favourable prior | `seal_10d40bbc7e5d` | `run_0781daaaa579` | `claim_0c78b50e0d1e` |
| Best two-point prior over every pair of rates and every weight | `seal_10d40bbc7e5d` | `run_ef8c66f69a8f` | `claim_0c78b50e0d1e` |

## Receipts for the grid test in section 9

| Result | Sealed source | Signed run | Claim |
|---|---|---|---|
| Scaled value and two-point share recomputed on grids of 0.05, 0.025 and 0.0125 | `seal_afd858640972` | `run_9d68c2bc8447` | `claim_828cb48cb237` |

## Two attempts that did not tighten the Poisson bracket

The bracket on V(M) in section 9 is one-sided in practice: the lower end comes
from a prior's Bayes risk, the upper end from the worst case of one rule, and the
width is therefore a statement about the search, not about the problem. Two
attempts to close it are recorded here because both failed and the failure is
informative.

1. Exact value by cutting planes on the dual. The relaxation returns 0.637963 at a
   cap of three against a best-response gap of 2.63e-1, so the row generation did
   not close, and the same program hits the iteration cap at a cap of five. No
   number from this route is used.
2. A clipped affine rule family, theta_hat(n) = clip(a n + b, 0, M), searched over
   a grid. The best member reaches a worst case of 0.732058 at a cap of three,
   which is marginally better than the 0.740000 already recorded, and 1.099510 at
   a cap of five, which is worse than the 1.000000 already recorded. The family is
   therefore not the right place to look.

Consequence for the text: section 9 quotes lower bounds and an asymptotic
constant, and makes no claim about the width of the finite-cap bracket. That
remains correct. A tighter bracket needs the exact minimax rule, and neither
route above produces one.

| Certified bracket for the Poisson game | `seal_207be7df84a9` | `run_73de80644fcb` | `claim_e35a97edd60e` |

