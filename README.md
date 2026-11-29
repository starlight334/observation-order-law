# The observation order law

Code and data for the paper *The Observation Order Law: How Much Shared-Failure
Risk Lower-Order Statistics Can Hide* (Liu and Xu).

The paper studies one question. Several models are run on the same cases and a
report gives the failure rate of every single model, every pair, and so on up to
groups of size r. The number a deployment decision actually needs is the rate at
which all m models fail together. That number is not determined by the report
unless r = m, and the size of the remaining range has a closed form.

## Contents

```
paper/manuscript.md      the manuscript
paper/figures/           the two figures, drawn by verify/v34_paper_figures.py
data/*.npz               predictions of four models on three public image sets
verify/*.py              the scripts that check the theory and redraw the figures
verify/out/*.json        their output, one file per script
PROVENANCE.md            which number comes from which run
```

## Running the checks

Python 3 with numpy is the only requirement. matplotlib is not used; the figures
are drawn with Pillow so that a plotting-library update cannot move a curve.

```
cd verify
python v01_fibre.py          # fibre geometry, parity closed form, dimension count
python v04_parity.py         # parity family, efficiency ratio, noise collapse
python v34_paper_figures.py  # the two figures
python v35_real_data.py      # the empirical section, from data/*.npz
```

Each script prints one PASS or FAIL line per check and writes a JSON file. The
intervals are computed by linear programming with the bundled two-phase simplex,
and every closed form is compared against those optima rather than against
another closed form.

Current state: 63 checks in `v01_fibre.py`, 63 in `v04_parity.py`, 10 in
`v34_paper_figures.py`, 12 in `v35_real_data.py`, 0 failures.

## Data

`data/` holds the predictions of four models (physics, ResNet-18, CTransPath,
Phikon) on CRC-VAL-7k, NCT-CRC-9k and PathMNIST-7k, together with the true
labels. Each file is a compressed numpy archive with keys `pred_<model>`,
`conf_<model>` and `y`. The image sets are public benchmarks; the caches carry no
patient or slide identifiers and no clinical outcome.

## Two corrections

The harness found two errors in an earlier Chinese teaching text on the same
subject, both now fixed in the manuscript.

1. The fibre dimension is `2^m - sum over k <= r of C(m,k)`, not
   `2^m - 1 - sum over k <= r of C(m,k)`. The measured dimensions are 15, 11, 5, 1
   for m = 4 and 31, 26, 16, 6, 1 for m = 5.
2. The bound `min_even + min_odd <= 2^(1-m)` is attained when each parity class is
   constant inside itself, not only for the uniform distribution.
   `p(00) = p(11) = 1/2` is a counterexample at m = 2.

## Scope

This is a theory paper. It makes no medical claim. The dynamic extension is not
tested on real data, and Section 11 of the manuscript says so.

## Relation to the companion preprint

The authors' preprint *Certifying Routing Gain under Partial Identification*
answers a different question for a different set of observables (the gain of a
switch between two models, certified from four numbers). It is not a special
case of this paper and this paper is not a revision of it. No result, table or
number is shared between the two; Section 2 of the manuscript states this in
full, and the two corrections listed above apply to an earlier Chinese teaching
text, not to the preprint.

## Citation and licence

See `CITATION.cff` and `LICENSE` (MIT).
