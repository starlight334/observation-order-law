# Marginal Data Cannot Certify High-Order Failure: Sharp Bounds, an Order Law, and the Cost of Estimation

Code and data for a paper on what lower-order reports can and cannot certify about
shared failure, when each member may take any finite number of values.

The paper is archived at DOI [10.5281/zenodo.24822073](https://doi.org/10.5281/zenodo.24822073) (all versions: [10.5281/zenodo.24782904](https://doi.org/10.5281/zenodo.24782904))
(CC BY 4.0). The code in this repository is MIT.

## What is here

```
paper/manuscript.md        the paper
paper/figures/             the two figures
verify/                    distribution theory: fibre, parity family, figure, caches
verify/extra/              estimation theory: uniformity, Poisson bracket, second layer
verify/out/                machine-readable output of each script
data/                      three public prediction caches
PROVENANCE.md              which receipt backs which number
```

## Running the checks

```
python verify/v01_fibre.py            63 checks
python verify/v04_parity.py           63 checks
python verify/v34_paper_figures.py    10 checks
python verify/v35_real_data.py        12 checks
python verify/extra/v47_uniform_and_geometry.py   10 checks
python verify/extra/v48_poisson_minimax.py         3 checks
python verify/extra/v49b_eta_unknown.py           11 checks
```

Each script prints a one-line summary and writes a JSON file under `verify/out/`.
A non-zero exit code means at least one check failed.

## What the checks are

The checks compare a closed form against an independent computation: a linear
program against a formula, a simulation against a variance expression, an
enumeration against a limit. They are checks of implementation on finite
instances. They are not proofs, and a passing check does not establish that a
theorem is true.

## Two results worth knowing before using this

The width of a target that needs all m members is not bounded away from the
trivial range by lower-order data. In one four-member example the widths at
orders one, two and three are 0.349781, 0.111652 and 0.042795.

The parity family makes all proper group rates uniform while the all-fail rate
moves. It gives a factor of 2^m − 1 in variance, and the factor goes to zero as
soon as any member's flip probability reaches one half.

## Scope

The caches are public benchmark predictions at patch level. There are no patient
identifiers and no clinical outcomes in this work, and nothing here is a clinical
claim.

## Relation to the companion preprint

The authors have a separate preprint on a routing problem. The two papers share
the frame of partial identification but neither is a special case of the other.
See Section 2 of the manuscript.

## License

MIT. See `LICENSE`.
