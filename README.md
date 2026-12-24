# Automorphism pruning for efficient symmetry number calculations with StereoMolGraph

This repository reproduces the manuscript benchmarks for VF2++ (stereo check after matching), SA-VF2++ (stereo check during matching) and SAP-VF2++ (SA-VF2++ with automorphism pruning).

## Reproduce the results

Run from the repository root with [Pixi](https://pixi.sh/). The original measurements are in [data/](data). Scripts write to `results/`.

| Command | Output |
| --- | --- |
| `pixi run --locked report` | Table 4 and Figure 5 data (`benchmark.csv`, `benchmark.dat`), Table 5 and timing summaries |
| `pixi run --locked check` | Tables 1–3, the ethane search in Figure 4 and checks of atom orders, generators and stereochemistry for all 22 models |
| `pixi run --locked figure` | `figure5.pdf` from the saved measurements (requires pdfLaTeX with PGFPlots 1.18) |

To inspect the stored data without installing the chemistry packages, run `python scripts/report.py` with Python 3.10 or later.

## Repeat the measurements

```sh
pixi run --locked benchmark --models ABQR
pixi run --locked benchmark
pixi run --locked -e rotors rotors
```

The first command runs a short subset. The second runs all 22 models and can take several hours. Each run creates a timestamped folder. Wall times depend on the machine. The original runs used Windows 11, an Intel Core i7-13650HX and Python 3.14.6.

**Molecular symmetry.** [A–P and Q–V](scripts/molecules.py) run separately, each in forward and reverse order. Each molecule–method pair starts a fresh process for one warm-up and three timed calls per pass. The limit is 600 s per call. Medians require all six timings. The timer excludes construction, initial C/H labels and generator diagnostics.

**Bond and external symmetry.** The third command repeats the [rotor calculations](scripts/rotors.py) with a 600 s limit for the full replay. Each method runs once to warm up and five times for timing, including label preparation. Only SAP-VF2++ was timed for O and P. The 15 bond and 19 external reference values come from the [symmetry number study](https://doi.org/10.1021/acs.jpca.6c04361) and its [supporting data](https://doi.org/10.5281/zenodo.21100102).

## StereoMolGraph versions

[pyproject.toml](pyproject.toml) and [pixi.lock](pixi.lock) use two revisions of [`feature/shared-automorphism-pruning`](https://github.com/maxim-papusha/StereoMolGraph/tree/feature/shared-automorphism-pruning). The molecular benchmark used [`de3e46a`](https://github.com/maxim-papusha/StereoMolGraph/commit/de3e46a6c2264e2b4574404b84b3035b5905b6aa). The bond and external calculations used [`f3144f7`](https://github.com/maxim-papusha/StereoMolGraph/commit/f3144f7540bee10484ab5ca89dd6b0efe5abe5db).
