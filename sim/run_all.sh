#!/usr/bin/env bash
# Simulation pipeline. Every step is restartable: finished shards and chunks are skipped.
# Usage: bash sim/run_all.sh WORKDIR   (WORKDIR holds the Ensembl 91 gene pickle and the K562 expression CSV, see below)
set -euo pipefail
W=${1:?work dir}
cd "$(dirname "$0")/.."
# inputs (not in the repository): $W/ens91_genes.pkl = pickle of voilr.gtf.read_gtf_exons on Homo_sapiens.GRCh38.91.gtf
#   $W/k562_salmon_sr.csv = tx_name,gene_name,estimates,runname,ntotal of method salmon_sr, cellLine K562, from the SG-NEx RDS
[ -f "$W/universe.pkl" ] || python3 sim/build_universe.py --gtf-cache "$W/ens91_genes.pkl" --expr "$W/k562_salmon_sr.csv" --out-dir "$W"
python3 sim/readlevel_check.py --universe "$W/universe.pkl" --out results/sim/readlevel_check.tsv
python3 sim/cardinality_check.py --universe "$W/universe.pkl" --out results/sim/cardinality_check.tsv
python3 sim/run_sim.py --universe "$W/universe.pkl" --out "$W/main" --variant main --workers 4
python3 sim/model_check.py --universe "$W/universe.pkl" --out results/sim/model_check.tsv --workers 4
for v in $(python3 -c "import json;print(' '.join(json.load(open('sim/config.json'))['variants']))"); do
  python3 sim/run_sim.py --universe "$W/universe.pkl" --out "$W/$v" --variant "$v" --workers 4
done
python3 sim/analyze_model_check.py --in results/sim/model_check.tsv --out results/sim/model_check_summary.tsv
for v in main $(python3 -c "import json;print(' '.join(json.load(open('sim/config.json'))['variants']))"); do
  python3 sim/analyze.py --run "$W/$v" --variant "$v" --out "results/sim/$v"
done
