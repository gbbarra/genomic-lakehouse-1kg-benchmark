#!/usr/bin/env bash
# Diagnóstico da Q5 que cabe na memória (só leitura). Uso: bash diag_q5_seguro.sh N [threads]
export MAMBA_ROOT_PREFIX=~/micromamba
eval "$(~/.local/bin/micromamba shell hook -s bash)"; micromamba activate strobe3
export RAIZ=~/strobe_v3/codigo BASE_DADOS=~/strobe_v3/dados_v3 REF_FA=~/strobe_v3/dados/ref/hg38_alt_masked_graph_v2.fa
cd ~/strobe_v3/codigo
python ~/strobe_v3/diag_q5_seguro.py "$@"
