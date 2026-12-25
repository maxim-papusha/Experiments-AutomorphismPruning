# Automorphism pruning for efficient symmetry number calculations with StereoMolGraph

This repository contains the benchmark code and molecular inputs. It compares VF2++ (stereo check after matching), SA-VF2++ (stereo check during matching) and SAP-VF2++ (SA-VF2++ with automorphism pruning). All measurements are generated locally in timestamped folders under `results/`, which Git ignores.

## Quick check

Install [Pixi](https://pixi.sh/) and run these commands from the repository root.

```sh
pixi run --manifest-path pyproject.toml --locked check
pixi run --manifest-path pyproject.toml --locked benchmark --models A
pixi run --manifest-path pyproject.toml --locked -e rotors external --models A --time
pixi run --manifest-path pyproject.toml --locked report
```

The untimed checks reproduce Tables 1–3 and the ethane trace in Figure 4. They verify the generator bounds and orbit products for all models, and check stereochemistry and chain reversal for Q–V.

## Full benchmarks

```sh
pixi run --manifest-path pyproject.toml --locked benchmark
pixi run --manifest-path pyproject.toml --locked -e rotors external
pixi run --manifest-path pyproject.toml --locked -e rotors external --time
pixi run --manifest-path pyproject.toml --locked -e rotors rotors
pixi run --manifest-path pyproject.toml --locked report
pixi run --manifest-path pyproject.toml --locked figure
```

The molecular benchmark can take several hours. The protocol uses a 600 s limit per call. Wall times depend on the machine.

- **Molecular symmetry (Table 4).** [A–P, Q–V and W](scripts/molecules.py) run separately, each in forward and reverse order. Each molecule–method pair starts a fresh process for one warm-up and three timed calls per pass. The timer excludes construction, initial element labels and generator diagnostics. Medians require all six timings. The script writes `molecular.jsonl`, `benchmark.csv` and `benchmark.dat`.
- **External estimates (Table 4).** The untimed run records orientation transfers in `estimates.csv`. The separate `--time` run writes `external.csv`. Exhaustive enumeration stores every mapping, so the protocol pairs the methods only for A–G, J, M, N, Q–T and W. Other models use pruning alone. Both commands accept `--models` with Table 4 letters.
- **Bond and reference calculations (Table 5).** The [input list](scripts/rotor_inputs.csv) specifies the structures, calculations and zero-based bond indices. [Transition states](scripts/transition_states.py) and reference structures follow the [symmetry number study](https://doi.org/10.1021/acs.jpca.6c04361) and its [supporting information](https://doi.org/10.5281/zenodo.21100102). The full replay has a 600 s limit and writes `rotors.csv`.

[Buckminsterfullerene](scripts/cages.py) is model W in Table 4. We preserve the cyclic order of the three neighbors at each carbon viewed from outside the ideal cage. The untimed check fits each permutation to the coordinates and verifies that the accepted mappings coincide with the proper rotations. Use `--models W` with `benchmark`, `external` and `external --time` to run the cage alone.

Table 5 covers ethane (A), full substitution by tert-butyl or C(t-Bu)₃ (X1 and X2), six combinations of these groups with each other or H (Y1–Y6), biphenyl and tert-butylbenzene (Z1–Z2), and three substituted ethanes with stereocenters on the measured bond (Z3–Z5). In Z3–Z5, atom 1 carries H, phenyl and tert-butyl. Atom 0 carries three H in Z3, two H and phenyl in Z4, and the same three groups as atom 1 in Z5. The script checks the S configuration of each stereocenter with RDKit and verifies the order of the subgroup fixing both endpoints outside the timer. Only the pruned search runs when the predicted order exceeds 3⁸.

The bond and external timers include label and descriptor preparation and exclude molecule construction. After one warm-up per method, five calls are timed with alternating order in paired tests. The scripts check agreement and report ratios of the exhaustive and pruned medians.

## Reports and Figure 5

`report` summarizes the latest local run of each available timing benchmark. To select earlier runs, pass file paths with `--molecular`, `--external` or `--rotors`. The molecular CSV and plot data are regenerated alongside the selected JSONL file.

`figure` requires a full molecular run and pdfLaTeX with PGFPlots 1.18. It writes `figure5.pdf` beside the molecular measurements. Use `figure --molecular PATH` if a subset was run more recently.

[pyproject.toml](pyproject.toml) and [pixi.lock](pixi.lock) select StereoMolGraph [de3e46a](https://github.com/maxim-papusha/StereoMolGraph/commit/de3e46a6c2264e2b4574404b84b3035b5905b6aa) for molecular benchmarks and [f3144f7](https://github.com/maxim-papusha/StereoMolGraph/commit/f3144f7540bee10484ab5ca89dd6b0efe5abe5db) for bond and external calculations.
