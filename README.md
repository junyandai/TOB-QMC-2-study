# TOB-QMC-2 simulation study

This repository contains guide trees, estimated trees of blobs and results for the CAMUS and level-2 simulations.

## Reproduce the figures and tables

Run these commands from the repository root with Python 3.10 or later.

~~~sh
python3 -m pip install -r requirements.txt
python3 scripts/tables.py
python3 scripts/figures.py
~~~

The scripts use the archived CSV files to generate 11 tables in `derived/tables/` and 15 PDF figures in `derived/figures/`. See the [script documentation](scripts/README.md) for metrics, reconstruction and rescoring.

To [benchmark reconstructions](scripts/README.md#runtime-and-peak-memory) on the original timed inputs, use `--timed-only --measure --run` with the external gene trees. New measurements go under `--out` (default `rerun/`). The figures and tables use the archived measurements.

We ran the benchmarks on AMD EPYC 7313 nodes using the `cbcb` account and partition with `highmem` QoS. See the [original CBCB Slurm settings](scripts/README.md#original-slurm-settings).

## Tree archives

| Dataset and input instructions | Archive | Guides | Estimates |
| --- | --- | ---: | ---: |
| [CAMUS](data/CAMUS-dataset/README.md) | [trees.tar.gz](data/CAMUS-dataset/trees.tar.gz) | 200 | 1,800 |
| [TOB-QMC level 2](data/TOB-QMC-dataset/README.md) | [trees.tar.gz](data/TOB-QMC-dataset/trees.tar.gz) | 600 | 5,600 |

Each archive contains one `guide.nwk` per input alongside its estimates. The Newick trees preserve tip labels and child order and omit branch lengths, internal labels and comments.

## Original inputs

Reconstruction requires the original gene trees. Rescoring requires the reference trees of blobs.

- Willson and Warnow, [CAMUS, Illinois Data Bank, version 2](https://doi.org/10.13012/B2IDB-6892704_V2)
- Dai, Han and Molloy, [TOB-QMC simulation data, Dryad](https://doi.org/10.5061/dryad.cjsxksnnp)
