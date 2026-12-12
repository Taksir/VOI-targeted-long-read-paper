# Value of information for targeted long-read RNA sequencing

Code, derivations, result tables and manuscript sources for the paper "Ranking genes for targeted long-read isoform quantification by value of information and by the K-value".

Author: Md Taksir Hasan Majumder, Department of Genetics, University of North Carolina at Chapel Hill (taksir@cs.unc.edu).

## What the paper does

We compare gene selection policies under a cap on targets and a shared read budget for isoform quantification.
In the main simulation, the grid search reduced equal-gene squared error by 17.3% to 70.0% relative to top K.
It beat depth ranking with same-sample design, but depth ranking won at caps of 200 and 500 when K562 Rep4 supplied the design.
On SG-NEx, short-read variance improved agreement with a pooled long-read reference more than the grid search did.
Matching the number of targets narrowed the gap. When scoring the same panels by expression, both K policies
outperformed the variance ranking and grid. The replay used existing reads and did not measure physical capture.

## Folder layout

| Path | Content |
| --- | --- |
| `src/voilr/` | Python package: read model, class matrices, K-value, Fisher information, rankings, estimator, panel policies, stopping rule |
| `sim/` | Simulation at equal long-read budget and the stopping-rule replay |
| `sgnex/` | Real-data experiment on SG-NEx reads (reduction of BAM files to class counts, panel experiment, summaries) |
| `theory/` | Derivations, one `.tex` file per part, with the proof status of each statement, plus `main.pdf` and the theory's own checks |
| `tests/` | Unit tests and independent numerical checks of the theory (`tests/theory/RESULTS.md` lists them) |
| `results/` | Small result tables and figures that every number in the paper comes from. No raw data |
| `paper/` | Manuscript sources (`main.tex`, `supplement.tex`, `main_jbcb.tex`), bibliography, figure scripts, number and reference checks, compiled PDFs |
| `tools/miniquant_k/` | Scripts that run miniQuant's `cal_K_value` on batches of genes (the miniQuant code itself is not included) |
| `env/` | `setup.sh` and `requirements.txt` |
| `data_manifest.tsv` | Every public input file with URL, size and checksum |

## Set up

The code was run on Ubuntu 24.04 with Python 3.13, on 4 cores, 16 GB of memory and at most 30 GB of disk.

```
bash env/setup.sh
export PYTHONPATH=src:.
```

`env/setup.sh` installs the Python packages of `env/requirements.txt`, samtools, minimap2, bedtools and a LaTeX toolchain with `apt-get` (it expects root). It skips what is already installed.

## Tests

```
python3 -m pytest tests
```

This runs the unit tests of the package, the SG-NEx helpers and the numerical checks of the theory. `tests/theory/RESULTS.md` lists each statement that was checked, its status, the number of cases and the command that repeats it. To rebuild that file and `results/theory_check/summary.tsv`, run `python3 tests/theory/make_results.py`.

## Input data

All inputs are public. `data_manifest.tsv` has one row per file: URL, size, checksum and the part of the project that uses it. No data file is stored in this repository.

- GENCODE v50 annotation from the EBI FTP site.
- SG-NEx annotation, expression tables and BAM files from the public bucket `sg-nex-data` (see github.com/GoekeLab/sg-nex-data for its documentation and terms of use). BAM files are streamed, reduced to class counts and deleted, so the disk never holds more than one at a time.
- The miniQuant supplement from Europe PMC (PMC12346831), which contains the miniQuant source and the K-bin table.

## Rebuilding the results

Every step skips work that is already done, so a stopped run can be started again with the same command. Run all commands from the repository root with `PYTHONPATH=src:.`. Time was recorded for two steps only: the stopping-rule replay takes about 46 seconds per replicate on one core, and one SG-NEx test configuration takes about 15 minutes for its replicate loop. The other steps were not timed.

### K-values from miniQuant's own code

`results/rankings/miniquant_code/README.md` describes the run and gives the licence note. The K tables it produced are in `results/rankings/miniquant_code/`. The miniQuant code has its own licence (PolyForm Noncommercial 1.0.0) and is not included here. To repeat the run, take the code from the miniQuant supplement and use `tools/miniquant_k/batch_gtf.py` and `tools/miniquant_k/run_batches.sh`.

### Genome-wide rankings

```
python3 -m voilr.rankings run --annotation gencode.v50.annotation.gtf.gz --cache WORK/gencode_genes.pkl --work WORK/gencode
python3 -m voilr.rankings run --annotation Homo_sapiens.GRCh38.91.gtf --cache WORK/ens91_genes.pkl --work WORK/ens91 \
    --expr WORK/k562_salmon_sr.csv --sample GIS_K562_Illumina_Rep3-Run1
python3 -m voilr.analyze --gencode WORK/gencode --ens91 WORK/ens91 --mq-xlsx MOESM3.xlsx \
    --mq-k results/rankings/miniquant_code/gencode_v50_kvalues_gene.tsv.gz \
    --mq-k-ens results/rankings/miniquant_code/ensembl91_kvalues_gene.tsv.gz --out results/rankings
```

`k562_salmon_sr.csv` has the columns `tx_name, gene_name, estimates, runname, ntotal` of method `salmon_sr` for cell line K562, taken from the SG-NEx table `combinedExpressionDataTranscript_19June2023.rds`. The two K tables are in `results/rankings/miniquant_code/`. The script stops with an error when a named input file is missing, because a missing K table would change the K ranking. Reading the miniQuant spreadsheet needs `openpyxl` (in `env/requirements.txt`). Details and caveats: `results/rankings/summary.md`.

### Simulation at equal budget

`WORKDIR` holds `ens91_genes.pkl` (pickle of `voilr.gtf.read_gtf_exons` on the Ensembl 91 GTF) and `k562_salmon_sr.csv`.

```
bash sim/run_all.sh WORKDIR
```

The settings are in `sim/config.json` (40 replicates for the main run, 16 for each variant). Each replicate is one shard, so the run can be stopped and continued. The script writes the tables into `results/sim/`, including the tables of the fewest-short-reads and matched-size baselines (`results/sim/added/`, from `sim/added_tables.py`) and the diagnostics of the Fisher form at the true usage (`sim/diag_oracle.py`, `sim/diag_oracle_prior.py`). Summary and caveats: `results/sim/summary.md`.

The two added baselines are the last two policies in the main, pilot10, design_rep4 and design_indep lists in `sim/config.json`. Run each simulation variant in a fresh output directory.
Existing shards are skipped. A subset run cannot add arms to a previously written shard.

### SG-NEx experiment

```
export SGNEX_WORK=/path/to/fresh/directory
for LINE in Hct116 MCF7 K562; do bash sgnex/rebuild.sh $LINE; done
for N in 0 1 2 3 4 5; do        # the six test configurations of sgnex/experiment.json
  python3 -m sgnex.experiment prep --test $N
  python3 -m sgnex.experiment run --test $N
  python3 -m sgnex.experiment run --test $N --only lowdepth,invvar_gridsize --tag added
  for V in design_alt ff_est01 ff_est03 ot80; do
    python3 -m sgnex.experiment run --test $N --variant $V
  done
done
python3 -m sgnex.analyze
for V in design_alt ff_est01 ff_est03 ot80; do python3 -m sgnex.analyze --variant $V; done
python3 -m sgnex.summarize
python3 -m sgnex.added_tables
python3 -m sgnex.figures
```

The variants are defined in `sgnex/experiment.json`: `design_alt` designs the panel from another Illumina replicate, `ff_est01` and `ff_est03` give the estimator and the design a full-length share of 0.1 or 0.3, and `ot80` sends 20% of the reads off target. `sgnex.summarize` reads the tables of all four variants. `sgnex.added_tables` writes the tables of the two added baselines and the per-cell-line view into `results/sgnex/added/`.

`sgnex/rebuild.sh` downloads and checks the annotation inputs, builds the gene models and class matrices, downloads each BAM file in turn, reduces it to class counts and deletes it. `sgnex/README.md` explains the inputs, in particular the sequin annotation. Set `SGNEX_OUT=DIR` to write the tables somewhere other than `results/sgnex/`; `sgnex.analyze`, `sgnex.summarize`, `sgnex.added_tables` and `sgnex.figures` all use it. `sgnex.added_tables` also reads the main-run tables `policy_runs.tsv.gz` and `panel_fed.tsv` from the same output directory. Settings: `sgnex/config.json` and `sgnex/experiment.json`. Summary and caveats: `results/sgnex/summary.md`.

### Stopping-rule replay

```
python3 sim/stopping_calibrate.py --universe WORKDIR/universe.pkl --out sim/stopping_lambda.json
python3 sim/run_stopping.py --universe WORKDIR/universe.pkl --out WORKDIR/stopping
python3 sim/analyze_stopping.py --run WORKDIR/stopping --out results/stopping
```

Settings: `sim/stopping_config.json` and `sim/stopping_lambda.json`. Summary and caveats: `results/stopping/summary.md`.

### Figures

```
bash paper/figures/make_all.sh
```

Each figure of the paper has one script in `paper/figures/` and reads only files in `results/`. See `paper/figures/README.md` for the inputs of each figure.

### Paper and supplement

From the repository root, regenerate the included LaTeX tables with `python3 paper/tools/make_supp_tables.py`. Compile the supplement first and keep its auxiliary file for cross-references.

```
cd paper
latexmk -pdf supplement.tex
latexmk -pdf main.tex
```

Build the supplement first: `main.tex` takes its cross-references to the supplement from `supplement.aux`.

`main_jbcb.tex` sets the same text in the layout of the Journal of Bioinformatics and Computational Biology. It needs `ws-jbcb.cls` and `ws-jbcb.bst` from the journal's author page. Put them in `paper/jbcb/` and run `latexmk -pdf main_jbcb.tex`. `main.tex` does not need them.

## Checks on the numbers and references

```
python3 paper/tools/check_numbers.py
```

`paper/numbers.tsv` lists selected numerical checks for `main.tex` and `supplement.tex` with the result file and the row or column it comes from. The script recomputes the numbers from the files in `results/` (or finds them in the named summary file), writes the table again and reports the claims that do not match. `paper/refs_verified.tsv` records for each reference the PubMed or DOI record it was checked against and the date. `python3 paper/tools/verify_refs.py` repeats that check online and needs network access.

## Statements and proof status

`theory/STATUS.md` lists each statement with its status: proved, refuted or open. `theory/statements.md` gives the statements in the form the numerical checks test. A statement that is not marked proved is not a result of the paper.

## Licence

The code in this repository is under the MIT licence (`LICENSE`). This covers the Python package, the scripts, the tests, the figure scripts and the result tables that the code writes. The licence does not cover the manuscript: `paper/main.tex`, `paper/supplement.tex`, `paper/main_jbcb.tex`, `paper/refs.bib`, the compiled PDFs and the figure images. All rights to these files stay with the author. Tables derived from SG-NEx, GENCODE and Ensembl data keep the terms of their sources (see `data_manifest.tsv`). The miniQuant code is not included and keeps its own licence.

## How to cite

Md Taksir Hasan Majumder. Ranking genes for targeted long-read isoform quantification by value of information and by the K-value.

## Use of AI

The author used AI tools for literature searching, language editing, error checking and code writing.
