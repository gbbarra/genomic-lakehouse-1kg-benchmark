#!/usr/bin/env python
"""Tempo do bcftools num joint já normalizado (norm -m -any -f feito uma vez).

Mede as oito consultas que, na campanha, normalizavam dentro do comando (Q1, Q2, Q3,
Q4, Q5, Q7, Q8, Q11), com os mesmos filtros, sem o `bcftools norm`. Mesmas condições da
campanha: cache frio por fadvise antes de cada repetição (com índices), BCF_THREADS,
três repetições em rodadas. Usa as funções da campanha só para leitura; escreve em
~/lakehouse_extra. O joint normalizado vem de concordancia_conjuntos.py.

Uso: run_extra.sh python medir_normalizado.py N [N ...]
"""
import csv
import os
import sys
import time
from datetime import datetime
from pathlib import Path

EXTRA = Path.home() / "lakehouse_extra"
CAMPANHA = Path.home() / "strobe_v3" / "codigo"
os.environ["RAIZ"] = str(EXTRA)
sys.path.insert(0, str(CAMPANHA))
import scripts.pipeline_noite as pn  # noqa: E402

REPS = int(os.environ.get("REPS", "3"))
SAIDA = EXTRA / "tempo_normalizado.csv"
(EXTRA / "logs").mkdir(parents=True, exist_ok=True)
Q5_AWK = Path.home() / "strobe_v3" / "q5_singletons.awk"


def comandos(n, backend, ids):
    d = EXTRA / "norm"
    alvo = d / (f"N{n}.norm.vcf.gz" if backend == "vcfgz" else f"N{n}.norm.bcf")
    ch, a, b = pn.BRCA1
    sps = pn._listas_superpop(ids[:n])
    conta = pn.CONTA_ALELOS

    def passes(regiao):
        r = f"-R {pn.PANEL_BED} " if regiao else ""
        partes = " ".join(
            f"bcftools view -S {f} --force-samples {r}{alvo} -Ou | "
            f"bcftools view -H -G -i 'N_PASS(GT=\"alt\")>=1' | {conta};"
            for sp, f in sorted(sps.items()))
        return "{ " + partes + " } | awk '{s+=$1} END{print s+0}'"

    cmds = {
        "Q1_brca1": f"bcftools view -H -r {ch}:{a}-{b} {alvo} | {conta}",
        "Q2_panel": f"bcftools view -H -R {pn.PANEL_BED} {alvo} | {conta}",
        "Q3_hom_alt": f"bcftools view -H -G -i 'N_PASS(GT=\"AA\")>=1' {alvo} | {conta}",
        "Q4_carriers": f"bcftools view -H -G -i 'N_PASS(GT=\"alt\")>=1' {alvo} | {conta}",
        "Q5_singletons": (f"bcftools query -i 'GT=\"alt\"' -f '%CHROM:%POS:%REF:%ALT\\t[%SAMPLE,]\\n' {alvo} "
                          f"| LC_ALL=C awk -f {Q5_AWK}"),
        "Q7_pop_join": passes(False),
        "Q8_high_vaf": (f"bcftools view -H -G -i 'N_PASS(GT=\"alt\" & FORMAT/AD[:1] / "
                        f"(FORMAT/AD[:0] + FORMAT/AD[:1]) > {pn.VAF_ALTA})>=1' {alvo} | {conta}"),
        "Q11_pop_freq": passes(True),
    }
    return alvo, {q: pn.preparar_cmd_bcftools(c) for q, c in cmds.items()}


def main():
    ids = pn.amostras()
    escalas = [int(x) for x in sys.argv[1:]]
    feitos = set()
    if SAIDA.exists():
        with open(SAIDA) as f:
            feitos = {(int(r["N"]), r["backend"], r["query"], int(r["rep"])) for r in csv.DictReader(f)}
    for rep in range(1, REPS + 1):
        for n in escalas:
            for backend in ("vcfgz", "bcf"):
                alvo, cmds = comandos(n, backend, ids)
                for q, cmd in cmds.items():
                    if (n, backend, q, rep) in feitos:
                        continue
                    pn.matar_orfaos(q)
                    frio = pn.esfriar([alvo], contexto=q)
                    m = pn.medir_comando(cmd, EXTRA / "logs" / "time.txt", timeout=6 * 3600)
                    linha = {"quando": datetime.now().isoformat(timespec="seconds"), "N": n,
                             "backend": backend, "query": q, "rep": rep, "rc": m["rc"],
                             "resultado": m["saida"], "wall_s": round(m["wall_s"], 3),
                             "user_s": m["user_s"], "sys_s": m["sys_s"], "maxrss_kb": m["maxrss_kb"],
                             "cpu_pct": m["cpu_pct"], "relogio_saltou": m["relogio_saltou"],
                             "arquivos_esfriados": frio, "bcf_threads": pn.BCF_THREADS}
                    novo = not SAIDA.exists()
                    with open(SAIDA, "a", newline="") as f:
                        w = csv.DictWriter(f, fieldnames=list(linha))
                        if novo:
                            w.writeheader()
                        w.writerow(linha)
                    print(f"rep{rep} N{n} {backend} {q}: {m['wall_s']:.1f} s rc={m['rc']} -> {m['saida']}",
                          flush=True)
                    time.sleep(1)


if __name__ == "__main__":
    main()
