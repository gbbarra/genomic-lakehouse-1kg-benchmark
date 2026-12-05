#!/usr/bin/env bash
# Só leitura: carrega o código da campanha v3 e entrega o texto das onze consultas a um gerador
# que fica fora desta pasta (Arquivo Suplementar S1 do artigo). Nada é gravado aqui.
# Uso: bash ~/strobe_v3/gerar_s1.sh <gerador.py> <saida.md>
set -eu
export MAMBA_ROOT_PREFIX=~/micromamba
eval "$(~/.local/bin/micromamba shell hook -s bash)"; micromamba activate strobe3
export RAIZ=~/strobe_v3/codigo BASE_DADOS=~/strobe_v3/dados_v3
export REF_FA=~/strobe_v3/dados/ref/hg38_alt_masked_graph_v2.fa PY=python
export ESCALAS=100,250,500,1000,2000,3202 CAMPANHA=v3_20261202
source $RAIZ/logs/escolha_threads.env
export THREADS=$THREADS_DUCK BCF_THREADS
cd $RAIZ
python "$1" "$2"
