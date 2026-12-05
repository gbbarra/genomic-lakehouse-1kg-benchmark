#!/usr/bin/env bash
# Campanha v3 completa, do zero (emendas 3 e 4). Ordem por prioridade para o artigo:
#   0. espera a máquina ficar quieta (10 min com < 1 núcleo fora do WSL e loadavg do WSL < 0,5)
#   1. portão do cache (aborta se reprovar)      2. tamanho
#   3. varredura de threads -> logs/escolha_threads.env
#   4. latência na configuração mais rápida de cada ferramenta (6 escalas x 3 reps) + concordância
#   5. controle de cache quente (N = 3.202)      6. ingestão 0 -> 1.000
#   7. latência num núcleo (núcleo 2), a mais longa, por último
set -u
export MAMBA_ROOT_PREFIX=~/micromamba
eval "$(~/.local/bin/micromamba shell hook -s bash)"; micromamba activate strobe3
export RAIZ=~/strobe_v3/codigo BASE_DADOS=~/strobe_v3/dados_v3 SSD_PATH=/mnt/d
export REF_FA=~/strobe_v3/dados/ref/hg38_alt_masked_graph_v2.fa PY=$(command -v python)
export ESCALAS=100,250,500,1000,2000,3202
export CAMPANHA=v3_20261202
cd $RAIZ
L=$RAIZ/logs/campanha_v3_noite.log
CARGA=$RAIZ/logs/carga_host.csv
msg() { echo "[$(date '+%F %T')] $*" | tee -a $L; }

msg "campanha $CAMPANHA, commit $(git rev-parse --short HEAD) — esperando a máquina ficar quieta"
quietos=0
while [ $quietos -lt 10 ]; do
  sleep 60
  fora=$(tail -n 4 $CARGA | awk -F, '{s+=$4; n++} END{if(n) printf "%.2f", s/n; else print 99}')
  la=$(cut -d" " -f1 /proc/loadavg)
  if awk -v f="$fora" -v l="$la" 'BEGIN{exit !(f < 1.0 && l < 0.5)}'; then
    quietos=$((quietos + 1))
  else
    [ $quietos -gt 0 ] || [ $(( 10#$(date +%M) % 10 )) -eq 0 ] && msg "ainda ocupada: fora do WSL $fora núcleos, loadavg WSL $la"
    quietos=0
  fi
done
msg "máquina quieta há 10 min — começando"

python scripts/portao_cache.py 2>&1 | tee -a $L
if [ "${PIPESTATUS[0]}" -ne 0 ]; then msg "PORTÃO REPROVADO — campanha não começa"; exit 1; fi

python scripts/pipeline_noite.py 3 2>&1 | tee -a $L

python scripts/varredura_threads.py 2>&1 | tee -a $L
if [ ! -s logs/escolha_threads.env ]; then msg "VARREDURA FALHOU — campanha para"; exit 1; fi
source logs/escolha_threads.env
msg "threads escolhidas: DuckDB=$THREADS_DUCK bcftools=$BCF_THREADS merge=$THREADS_BCF_MERGE conversão=$PROCS_CONV"

THREADS=$THREADS_DUCK BCF_THREADS=$BCF_THREADS SUFIXO_RESULTADO=_multi \
  python scripts/pipeline_noite.py 4,5,6,7 2>&1 | tee -a $L
msg "latência na melhor configuração encerrada"

CACHE=quente ESCALAS=3202 THREADS=$THREADS_DUCK BCF_THREADS=$BCF_THREADS SUFIXO_RESULTADO=_quente \
  python scripts/pipeline_noite.py 4,5,6 2>&1 | tee -a $L
msg "cache quente encerrado"

THREADS_BCF=$THREADS_BCF_MERGE PROCS_CONV=$PROCS_CONV python scripts/ingestao.py 2>&1 | tee -a $L
msg "ingestão encerrada"

PIN_CORE=2 THREADS=1 BCF_THREADS=0 SUFIXO_RESULTADO=_um \
  python scripts/pipeline_noite.py 4,5,6,7 2>&1 | tee -a $L
msg "campanha encerrada"
