#!/usr/bin/env bash
# Emenda 8, segunda tentativa (05/12/2026). A primeira (00h12) falhou nas 36 medidas com rc=255:
# com_threads_bcftools reescrevia o `bcftools query` que lê da entrada padrão. Corrigido em
# scripts/v3_util.py, com teste. Os arquivos da tentativa que falhou (*_q5c.csv) ficam como estão.
#   1. Q5 corrigida, cache frio: 6 escalas x 2 formatos x 3 repetições  -> resultados/*_q5c2.csv
#   2. Emenda 8b: Q5 corrigida, cache quente, N = 3.202, 1 repetição     -> resultados/*_q5c_quente.csv
#   3. diagnóstico da Q5 em N = 3.202 que cabe na memória (não cronometrado, só leitura)
set -u
export MAMBA_ROOT_PREFIX=~/micromamba
eval "$(~/.local/bin/micromamba shell hook -s bash)"; micromamba activate strobe3
export RAIZ=~/strobe_v3/codigo BASE_DADOS=~/strobe_v3/dados_v3 SSD_PATH=/mnt/d
export REF_FA=~/strobe_v3/dados/ref/hg38_alt_masked_graph_v2.fa PY=$(command -v python)
export ESCALAS=100,250,500,1000,2000,3202 CAMPANHA=v3_20261202
cd $RAIZ
L=$RAIZ/logs/campanha_v3_noite.log
CARGA=$RAIZ/logs/carga_host.csv
msg() { echo "[$(date '+%F %T')] $*" | tee -a $L; }
source logs/escolha_threads.env

esperar_quieto() {
  local quietos=0
  while [ $quietos -lt 10 ]; do
    sleep 60
    fora=$(tail -n 4 $CARGA | awk -F, '{s+=$4; n++} END{if(n) printf "%.2f", s/n; else print 99}')
    la=$(cut -d" " -f1 /proc/loadavg)
    if awk -v f="$fora" -v l="$la" 'BEGIN{exit !(f < 1.0 && l < 0.5)}'; then
      quietos=$((quietos + 1))
    else
      quietos=0
    fi
  done
}

msg "Emenda 8 (2a tentativa): esperando a máquina ficar quieta"
esperar_quieto
msg "Emenda 8 (2a tentativa): Q5 corrigida, cache frio, 6 escalas x 2 formatos x 3 repetições"
Q5_CORRIGIDA=1 QUERIES=Q5_singletons THREADS=$THREADS_DUCK BCF_THREADS=$BCF_THREADS \
  SUFIXO_RESULTADO=_q5c2 python scripts/pipeline_noite.py 5 2>&1 | tee -a $L
msg "Emenda 8 (2a tentativa): cache frio encerrado"

esperar_quieto
msg "Emenda 8b: Q5 corrigida, cache quente, N = 3.202, 2 formatos, 1 repetição"
CACHE=quente Q5_CORRIGIDA=1 QUERIES=Q5_singletons ESCALAS=3202 REPS_BCFTOOLS=1 REPS_BCFTOOLS_RAPIDAS=1 \
  THREADS=$THREADS_DUCK BCF_THREADS=$BCF_THREADS SUFIXO_RESULTADO=_q5c_quente \
  python scripts/pipeline_noite.py 5 2>&1 | tee -a $L
msg "Emenda 8b encerrada"

msg "Emenda 8: diagnóstico da Q5 em N = 3.202 (versão que cabe na memória)"
bash ~/strobe_v3/diag_q5_seguro.sh 3202 > ~/strobe_v3/diag_q5_3202.txt 2>&1
msg "Emenda 8: diagnóstico encerrado (rc=$?), saída em ~/strobe_v3/diag_q5_3202.txt"
msg "Emenda 8 (2a tentativa) encerrada"
