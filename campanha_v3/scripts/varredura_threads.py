#!/usr/bin/env python
"""Emenda 4 — varredura de threads: em que configuração cada ferramenta roda mais rápido.

Mede, com cache frio e nada mais rodando, cada ferramenta em vários números de threads, e
escolhe para a campanha o mais rápido (regra `escolher_threads`: até 5% do mínimo, vence o
menor k). As escolhas vão para logs/escolha_threads.env, que a campanha lê.

  DuckDB         SET threads = 1, 2, 4, 8, 16       Q4, Q5, Q7 em N = 1.000, 3 repetições
  bcftools       --threads 0, 1, 2, 4, 8, 16        Q4 e Q5 em N = 500, VCF.gz e BCF, 2 rep.
                 (0 = sem a opção)
  merge          --threads 0, 2, 4, 8, 16           passo 500 -> 525 da ingestão: re-merge de
                                                    525 VCFs + cascade (lote de 25, depois
                                                    joint N500 + lote), 2 repetições
  conversão      4, 8, 16 processos                 25 VCFs -> Parquet, 2 repetições

As repetições do bcftools, do merge e da conversão são intercaladas entre configurações
(rodada 1 de todos os k, depois rodada 2) para que uma deriva da máquina não favoreça um k.
"""
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scripts import pipeline_noite as P  # noqa: E402
from scripts.v3_util import escolher_threads, total_medianas  # noqa: E402

def _lista(nome, padrao):
    v = os.environ.get(nome)
    return [int(x) for x in v.split(",")] if v else padrao


K_DUCK = _lista("VARR_K_DUCK", [1, 2, 4, 8, 16])
K_BCF = _lista("VARR_K_BCF", [0, 1, 2, 4, 8, 16])
K_MERGE = _lista("VARR_K_MERGE", [0, 2, 4, 8, 16])
K_CONV = _lista("VARR_K_CONV", [4, 8, 16])
N_DUCK = int(os.environ.get("VARR_N_DUCK", "1000"))
N_BCF = int(os.environ.get("VARR_N_BCF", "500"))
N_MERGE = int(os.environ.get("VARR_N_MERGE", "500"))   # joint âncora; o lote são as 25 seguintes
TRAB = P.RAIZ / "tmp_varredura"
CSV = P.SAIDA / "varredura_threads.csv"
ENV = P.LOGS / "escolha_threads.env"


def registrar(ferramenta, k, rep, tempo, detalhe=""):
    P.append_csv(CSV, ["campanha", "ferramenta", "k", "rep", "tempo_s", "detalhe"],
                 [[P.CAMPANHA, ferramenta, k, rep, f"{tempo:.3f}", detalhe]])
    P.log(f"  varredura {ferramenta} k={k} r{rep}: {tempo:.1f}s {detalhe}")


def rodar_pipeline(fase, extra):
    env = dict(os.environ, **{k: str(v) for k, v in extra.items()})
    r = subprocess.run([P.PY, str(P.RAIZ / "scripts" / "pipeline_noite.py"), fase], env=env)
    if r.returncode != 0:
        raise RuntimeError(f"pipeline fase {fase} falhou com {extra}")


def linhas(arquivo):
    if not arquivo.exists():
        return []
    return [r for r in csv.DictReader(arquivo.open()) if r.get("campanha") == P.CAMPANHA]


def varrer_duckdb():
    tot = {}
    for k in K_DUCK:
        suf = f"_varr_duck_k{k}"
        rodar_pipeline("4", {"ESCALAS": N_DUCK, "QUERIES": "Q4_carriers,Q5_singletons,Q7_pop_join",
                             "REPS_DUCKDB": 3, "THREADS": k, "SUFIXO_RESULTADO": suf})
        tot[k] = total_medianas(linhas(P.SAIDA / f"duckdb_raw{suf}.csv"), ["query"])
        registrar("duckdb", k, "total", tot[k], f"soma das medianas Q4+Q5+Q7, N={N_DUCK}")
    return tot


def varrer_bcftools():
    for rep in (1, 2):
        for k in K_BCF:
            rodar_pipeline("5", {"ESCALAS": N_BCF, "QUERIES": "Q4_carriers,Q5_singletons",
                                 "REPS_BCFTOOLS": rep, "REPS_BCFTOOLS_RAPIDAS": rep,
                                 "BCF_THREADS": k, "SUFIXO_RESULTADO": f"_varr_bcf_k{k}"})
    tot = {}
    for k in K_BCF:
        tot[k] = total_medianas(linhas(P.SAIDA / f"bcftools_raw_varr_bcf_k{k}.csv"),
                                ["query", "backend"])
        registrar("bcftools", k, "total", tot[k], f"soma das medianas Q4+Q5 x 2 formatos, N={N_BCF}")
    return tot


def sh(cmd):
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd]).returncode == 0


def opt(k):
    return f"--threads {k}" if k > 0 else ""


def varrer_merge(ids):
    vcfs = [P.VCF_DIR / f"{s}.exome.vcf.gz" for s in ids]
    m, m2 = N_MERGE, N_MERGE + 25
    ancora = P.JOINT_VCF / f"N{m}.vcf.gz"
    lista_re = TRAB / "lista_re.txt"
    lista_re.write_text("\n".join(map(str, vcfs[:m2])) + "\n")
    lista_lote = TRAB / "lista_lote.txt"
    lista_lote.write_text("\n".join(map(str, vcfs[m:m2])) + "\n")
    por_k = {k: [] for k in K_MERGE}
    for rep in (1, 2):
        for k in K_MERGE:
            P.matar_orfaos()
            P.esfriar(vcfs[:m2] + [ancora], contexto=f"merge k={k} r{rep}")
            t0 = time.perf_counter()
            ok = sh(f"bcftools merge -l {lista_re} -O z -o {TRAB}/re.vcf.gz {opt(k)} 2>/dev/null "
                    f"&& bcftools index -t -f {TRAB}/re.vcf.gz 2>/dev/null")
            t_re = time.perf_counter() - t0
            P.esfriar(vcfs[m:m2] + [ancora], contexto=f"cascade k={k} r{rep}")
            t0 = time.perf_counter()
            ok = ok and sh(f"bcftools merge -l {lista_lote} -O z -o {TRAB}/lote.vcf.gz {opt(k)} "
                           f"2>/dev/null && bcftools index -t -f {TRAB}/lote.vcf.gz 2>/dev/null "
                           f"&& bcftools merge {ancora} {TRAB}/lote.vcf.gz -O z "
                           f"-o {TRAB}/casc.vcf.gz {opt(k)} 2>/dev/null "
                           f"&& bcftools index -t -f {TRAB}/casc.vcf.gz 2>/dev/null")
            t_casc = time.perf_counter() - t0
            if not ok:
                raise RuntimeError(f"merge falhou com k={k}")
            por_k[k].append(t_re + t_casc)
            registrar("merge", k, rep, t_re + t_casc, f"re-merge {t_re:.1f} + cascade {t_casc:.1f}")
            for f in TRAB.glob("*.vcf.gz*"):
                f.unlink()
    return {k: sum(v) / len(v) for k, v in por_k.items()}   # média de 2 = mediana de 2


def varrer_conversao(ids):
    lote = ids[N_MERGE:N_MERGE + 25]
    vcfs = [P.VCF_DIR / f"{s}.exome.vcf.gz" for s in lote]
    por_k = {k: [] for k in K_CONV}
    for rep in (1, 2):
        for k in K_CONV:
            saida = TRAB / "pq"
            shutil.rmtree(saida, ignore_errors=True)
            saida.mkdir()
            P.matar_orfaos()
            P.esfriar(vcfs, contexto=f"conversão k={k} r{rep}")

            def um(sid):
                r = subprocess.run([P.PY, str(P.CONV), str(P.VCF_DIR / f"{sid}.exome.vcf.gz"),
                                    str(saida / f"{sid}.parquet"), "3"], capture_output=True)
                return r.returncode == 0
            t0 = time.perf_counter()
            with ThreadPoolExecutor(max_workers=k) as ex:
                ok = all(ex.map(um, lote))
            dt = time.perf_counter() - t0
            if not ok:
                raise RuntimeError(f"conversão falhou com {k} processos")
            por_k[k].append(dt)
            registrar("conversao", k, rep, dt, "25 VCFs")
    shutil.rmtree(TRAB / "pq", ignore_errors=True)
    return {k: sum(v) / len(v) for k, v in por_k.items()}


def main():
    TRAB.mkdir(parents=True, exist_ok=True)
    ids = P.amostras()
    P.log("=" * 70)
    P.log(f"VARREDURA DE THREADS (emenda 4) — campanha {P.CAMPANHA}")
    escolha = {}
    escolha["THREADS_DUCK"] = escolher_threads(varrer_duckdb())
    escolha["BCF_THREADS"] = escolher_threads(varrer_bcftools())
    escolha["THREADS_BCF_MERGE"] = escolher_threads(varrer_merge(ids))
    escolha["PROCS_CONV"] = escolher_threads(varrer_conversao(ids))
    ENV.write_text("".join(f"export {k}={v}\n" for k, v in escolha.items()))
    P.log(f"ESCOLHA: {escolha}")
    shutil.rmtree(TRAB, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
