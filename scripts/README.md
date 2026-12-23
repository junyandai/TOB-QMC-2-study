# Simulation analysis and reconstruction

Run commands from the repository root. The [figure and table scripts](../README.md#reproduce-the-figures-and-tables) both accept `--out DIRECTORY`.

## Simulation files

Within each dataset, `size`, `ils` and `replicate` identify a case. CAMUS leaves `ils` blank. Read replicate IDs as text to preserve leading zeros.

| File | Fields |
| --- | --- |
| `cases.csv` | Actual taxon and locus counts, reference split count R |
| `accuracy.csv` | Method, selection rule, estimated split count S and splits shared with the reference C |
| `resources.csv` | Method, elapsed seconds and peak RSS in MiB for each timed input |

F1 = 2C/(R+S), FNR = (R−C)/R and FPR = (S−C)/S. Summaries cover 50 networks per condition and omit undefined rates. F1 equals one when both trees have no nontrivial splits.

For a guide with G nontrivial splits and H shared with the reference, L = H − C counts genuine splits lost, F = G − H counts extra guide splits and D = G − S − L counts extra splits removed. The scripts report D/F when F > 0.

The TOB-QMC comparisons include `guide`, `tob_default`, `tob_3f1a`, `dse_b1` and `t1_b1`. The CAMUS anchor analysis compares the fixed-anchor control `dse_a` with `dse_b1`. DSE and T1 use the same training and evaluation bins in both rounds, as recorded in [rounds.tsv](rounds.tsv).

ECToBlob uses multipartitions with `bon` or `bbc` correction. Beta is 1 for methods with the suffix `_no_star` and 0.95 otherwise. At simulation sizes 50 and 100, each run contributes separate early and late trees. The main comparison uses the late tree. The sensitivity analysis compares both rules.

## Reconstruct estimates using external inputs

TOB-QMC runs require a [TREE-QMC](https://github.com/molloy-lab/TREE-QMC) build supporting the options in [reproduce.py](reproduce.py), including `--anchor-likelihood` for TOB-QMC-2 and `--tob-fwer` for the original searches. ECToBlob runs require R with `ape` and `MSCquartets` 3.3.

By default, `reproduce.py` prints the selected commands. Add `--run` to execute them. Use `--binary` and `--rscript` to specify executables. Without filters, the script selects all runs for the dataset.

~~~sh
python3 scripts/reproduce.py camus --inputs external/camus --size 50 --replicate 00 --method dse_b1
python3 scripts/reproduce.py level2 --inputs external/estimated --size 50 --ils 0.25 --replicate network_1 --method tob_3f1a
python3 scripts/reproduce.py level2 --inputs external/estimated --size 100 --ils 1.0 --method ectoblob_bon_no_star
~~~

The script reads `guide.nwk` directly from each dataset’s `trees.tar.gz`, writes final Newick trees under `rerun/` or `--out DIRECTORY` and reports any unrooted split differences from the archived results. It refuses to overwrite existing trees.

## Runtime and peak memory

`--timed-only` selects the original benchmark inputs. `--measure` records wall time and peak RSS for each selected run on Linux or macOS. As with other reconstructions, omit `--run` to preview the commands.

~~~sh
python3 scripts/reproduce.py camus --inputs external/camus --size 50 --method dse_b1 --timed-only --measure --run --out benchmark
~~~

This example measures replicates `00`, `01` and `02` and writes `benchmark/CAMUS-dataset/resources.csv`. Level-2 runs write `benchmark/TOB-QMC-dataset/resources.csv` with the same `--out`. Each process contributes one row after its trees match the archived topologies. ECToBlob produces both early and late trees in one process. Use a fresh output directory to repeat a run.

The study reports arithmetic means across the three inputs with the smallest numeric replicate IDs at each size. We used the same level-2 networks across ILS settings.

Each run starts a fresh single-threaded process. The script stages and pre-reads inputs in `SLURM_TMPDIR` or the system temporary directory. Choose node-local storage for this directory.

Wall time runs from immediately before process launch through exit (`time.perf_counter`), including input reading, inference and output. It excludes guide estimation, staging, pre-reading and validation. The script obtains peak RSS from `os.wait4` for that process and converts Linux KiB or macOS bytes to MiB. Plots use decimal MB.

### Original Slurm settings

We ran the benchmarks on the CBCB cluster. Each allocation requested exclusive use of one AMD EPYC 7313 node, one task, one CPU, 256 GiB of memory and a 24-hour time limit.

~~~text
sbatch allocation options
  --partition=cbcb --account=cbcb --qos=highmem --constraint=EPYC-7313
  --nodes=1 --ntasks=1 --cpus-per-task=1
  --mem=256G --time=24:00:00 --exclusive

srun job-step options
  --exclusive --exact --nodes=1 --ntasks=1 --cpus-per-task=1
  --cpu-bind=verbose,cores --mem-bind=verbose,local
~~~

We verified CPU affinity and local NUMA memory binding before and after timing. These settings document the original environment. For runs on another cluster, use your site's account, partition, QoS and hardware constraints.

`reproduce.py` runs the selected methods sequentially, limits library threads to one and pins the process to one allowed CPU on Linux. The scheduler controls exclusivity, memory binding and resource limits.

## Check simulation scores

~~~sh
python3 scripts/rescore.py camus --inputs external/camus --out rescored/camus
python3 scripts/rescore.py level2 --inputs external/truth --out rescored/level2
python3 scripts/rescore.py level2 --inputs external/truth --trees rerun --out rescored/reruns
~~~

`rescore.py` recomputes R, S and C against the external references and compares them with the archived counts. Taxon and locus counts come from `cases.csv`. With `--trees`, it scores only the supplied estimates and their matching archived guides. Choose a new output directory for each run.
