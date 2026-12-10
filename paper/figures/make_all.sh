#!/usr/bin/env bash
# Build all five figures from files in results/. Run after env/setup.sh. Usage: bash paper/figures/make_all.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
for s in make_fig1_overview.py make_fig2_rankings.py make_fig3_simulation.py make_fig4_sgnex.py make_fig5_stopping.py; do
  echo "== $s"; python3 "$s"
done
ls -l fig*.pdf
