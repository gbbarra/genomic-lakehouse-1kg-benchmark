#!/usr/bin/env python
"""Emenda 6 — lotes de 25 amostras em coorte grande (aprovada pelo autor em 03/12/2026).

A curva principal (`ingestao.py`) vai de 0 a 1.000. Aqui se mede o mesmo passo de 25
amostras em duas coortes grandes, 1.975 -> 2.000 e 3.177 -> 3.202, com 3 repetições, nas
quatro estratégias da curva (conversão, depósito, reconstrução, merge no joint) mais a
recodificação em BCF.

Diferenças em relação à curva, todas registradas no CSV:

  * Joint âncora (não medido). O merge no joint precisa do joint de N_de amostras. Ele é
    montado por UM merge dos blocos de 50 amostras já feitos no preparo
    (`dados_v3/preparo/blocos`) mais as amostras que sobram, na ordem estratificada.
    Montá-lo por 79 ou 127 merges sucessivos de 25 levaria horas e não é medição.
  * Cache frio. Cada operação medida parte com os arquivos que lê fora do page cache
    (`esfriar`, como na varredura de threads): sem isso, as repetições 2 e 3 leriam os
    VCFs da memória.
  * Reconstrução. Primeiro tenta-se o mesmo comando da curva (um `bcftools merge -l` com
    todos os VCFs per-sample), com teto de memória virtual. Se ele falhar, a reconstrução
    daquele passo passa a ser feita em dois níveis — blocos de 50 VCFs, depois um merge dos
    blocos —, com o tempo dos dois níveis somado. A coluna `remerge_metodo` diz qual foi.
"""
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from scripts import ingestao as I       # noqa: E402
from scripts import pipeline_noite as P  # noqa: E402

PASSOS_G = [(1975, 2000), (3177, 3202)]
REPS_G = int(os.environ.get("REPS_G", "3"))
BLOCO_PREPARO = 50
BLOCOS_DIR = Path(os.environ.get("BLOCOS_DIR",
                                 str(Path.home() / "strobe_v3" / "dados_v3" / "preparo" / "blocos")))
TRAB_G = I.RAIZ / "tmp_ingestao_grande"
CSV_G = I.SAIDA / "ingestao_grande.csv"
# teto de memória virtual de cada bcftools (KB): falha limpa em vez de acionar o OOM killer
TETO_KB = int(os.environ.get("TETO_MEM_KB", str(18 * 1024 * 1024)))

CABECALHO = ["campanha", "n_de", "n_para", "n_lote", "rep",
             "parquet_conversao_s", "parquet_deposito_s",
             "vcfgz_remerge_s", "remerge_metodo", "vcfgz_cascade_s", "bcf_s",
             "joint_vcfgz_bytes", "joint_bcf_bytes",
             "cpu_conversao_s", "cpu_deposito_s", "cpu_remerge_s", "cpu_cascade_s", "cpu_bcf_s",
             "threads_bcf", "procs_conv", "ancora_s"]


# --------------------------------------------------------------- funções puras
def plano_ancora(n_de: int, bloco: int = BLOCO_PREPARO) -> tuple[int, int]:
    """(número de blocos do preparo usados, amostras avulsas depois deles).

    Os blocos cobrem as primeiras `bloco * k` amostras da ordem estratificada; o resto até
    `n_de` entra como VCFs per-sample no mesmo merge.
    """
    if n_de <= 0 or bloco <= 0:
        raise ValueError("n_de e bloco têm de ser positivos")
    k = n_de // bloco
    return k, n_de - k * bloco


def pendentes(caminho_csv, passos, reps: int) -> list[tuple[int, int, int]]:
    """(n_de, n_para, rep) que ainda faltam; linhas sem tempo de merge não contam."""
    feitos = set()
    caminho_csv = Path(caminho_csv)
    if caminho_csv.exists():
        with caminho_csv.open() as f:
            for r in csv.DictReader(f):
                try:
                    if r["vcfgz_cascade_s"] and r["vcfgz_remerge_s"]:
                        feitos.add((int(r["n_de"]), int(r["rep"])))
                except (KeyError, ValueError, TypeError):
                    continue
    return [(a, b, rep) for a, b in passos for rep in range(1, reps + 1) if (a, rep) not in feitos]


def blocos_de(itens: list, tamanho: int) -> list[list]:
    if tamanho <= 0:
        raise ValueError("o tamanho do bloco tem de ser positivo")
    return [itens[i:i + tamanho] for i in range(0, len(itens), tamanho)]


# --------------------------------------------------------------- execução
def sh_teto(cmd: str) -> bool:
    return I.sh(f"ulimit -v {TETO_KB}; {cmd}")


def amostras_do_joint(caminho) -> list[str]:
    r = subprocess.run(["bcftools", "query", "-l", str(caminho)], capture_output=True, text=True)
    return r.stdout.split()


def montar_ancora(ids, n_de) -> tuple[Path, float]:
    ancora = TRAB_G / f"ancora_N{n_de}.vcf.gz"
    I._seguro(ancora)
    if I.joint_integro(ancora) and amostras_do_joint(ancora) == ids[:n_de]:
        I.log(f"  âncora N={n_de} já existe e confere")
        return ancora, 0.0
    k, resto = plano_ancora(n_de)
    entradas = [BLOCOS_DIR / f"bloco_{i:03d}.vcf.gz" for i in range(k)]
    entradas += [P.VCF_DIR / f"{s}.exome.vcf.gz" for s in ids[k * BLOCO_PREPARO:n_de]]
    faltam = [e for e in entradas if not e.exists()]
    if faltam:
        raise RuntimeError(f"entradas da âncora ausentes: {faltam[:3]}")
    lst = TRAB_G / f"ancora_lista_{n_de}.txt"
    I._seguro(lst)
    lst.write_text("".join(f"{e}\n" for e in entradas))
    I.log(f"  montando âncora N={n_de}: {k} blocos de {BLOCO_PREPARO} + {resto} VCFs (não medido)")
    dt, ok, _ = I.cronometrar(lambda: sh_teto(
        f"bcftools merge -l {lst} -O z -o {ancora} --threads {I.THREADS_BCF} 2>/dev/null "
        f"&& bcftools index -t -f {ancora} 2>/dev/null"))
    if not ok or not I.joint_integro(ancora):
        raise RuntimeError(f"falha ao montar a âncora N={n_de}")
    if amostras_do_joint(ancora) != ids[:n_de]:
        raise RuntimeError(f"âncora N={n_de} com amostras fora da ordem estratificada")
    lst.unlink()
    I.log(f"  âncora N={n_de} pronta em {dt:.0f}s ({ancora.stat().st_size/1e9:.2f} GB)")
    return ancora, dt


def remerge_dois_niveis(vcfs, saida) -> bool:
    pecas = []
    for i, grupo in enumerate(blocos_de(vcfs, BLOCO_PREPARO)):
        lst = TRAB_G / f"re_bloco_{i:03d}.txt"
        peca = TRAB_G / f"re_bloco_{i:03d}.vcf.gz"
        lst.write_text("".join(f"{v}\n" for v in grupo))
        if not sh_teto(f"bcftools merge -l {lst} -O z -o {peca} --threads {I.THREADS_BCF} "
                       f"2>/dev/null && bcftools index -t -f {peca} 2>/dev/null"):
            return False
        pecas.append(peca)
    lst = TRAB_G / "re_blocos.txt"
    lst.write_text("".join(f"{p}\n" for p in pecas))
    return sh_teto(f"bcftools merge -l {lst} -O z -o {saida} --threads {I.THREADS_BCF} 2>/dev/null "
                   f"&& bcftools index -t -f {saida} 2>/dev/null")


def limpar():
    for p in TRAB_G.glob("*"):
        if p.name.startswith("ancora_N"):
            continue
        I._seguro(p)
        if p.is_dir():
            shutil.rmtree(p)
        else:
            p.unlink()


def main() -> int:
    ids = P.amostras()
    if len(ids) < max(b for _, b in PASSOS_G):
        raise RuntimeError(f"só {len(ids)} amostras na ordem; a Emenda 6 precisa de 3.202")
    I._seguro(TRAB_G)
    TRAB_G.mkdir(parents=True, exist_ok=True)
    fila = pendentes(CSV_G, PASSOS_G, REPS_G)
    if not fila:
        I.log("Emenda 6: lotes em coorte grande já completos — nada a fazer")
        return 0
    I.log("=" * 70)
    I.log(f"EMENDA 6 — lotes de 25 em coorte grande: {PASSOS_G}, {REPS_G} repetições "
          f"({len(fila)} pendentes)")
    I.log("=" * 70)
    I._seguro(CSV_G)
    novo = not CSV_G.exists()
    metodo = {}
    with open(CSV_G, "a", newline="") as fh:
        w = csv.writer(fh)
        if novo:
            w.writerow(CABECALHO)
        n_atual, ancora, t_anc = None, None, 0.0
        for n_de, n_para, rep in fila:
            if n_de != n_atual:
                if ancora is not None:          # âncora do passo anterior não serve mais
                    for p in (ancora, Path(str(ancora) + ".tbi")):
                        p.unlink(missing_ok=True)
                ancora, t_anc = montar_ancora(ids, n_de)
                n_atual = n_de
            lote = ids[n_de:n_para]
            vcf_lote = [P.VCF_DIR / f"{s}.exome.vcf.gz" for s in lote]
            vcf_todos = [P.VCF_DIR / f"{s}.exome.vcf.gz" for s in ids[:n_para]]
            I.log(f"passo {n_de} -> {n_para}, repetição {rep}/{REPS_G}")

            # (a) conversão do lote em Parquet, PROCS_CONV processos
            lake = TRAB_G / "lake_conv"
            lake.mkdir(exist_ok=True)
            P.esfriar(vcf_lote, contexto=f"E6 conv {n_para} r{rep}")

            def _conv():
                from concurrent.futures import ThreadPoolExecutor

                def um(sid):
                    r = subprocess.run([P.PY, str(P.CONV), str(P.VCF_DIR / f"{sid}.exome.vcf.gz"),
                                        str(lake / f"{sid}.parquet"), "3"],
                                       capture_output=True, text=True)
                    return r.returncode == 0
                with ThreadPoolExecutor(max_workers=I.PROCS_CONV) as ex:
                    return all(ex.map(um, lote))
            t_conv, ok_conv, c_conv = I.cronometrar(_conv)

            # (b) depósito de Parquet pronto
            dep = TRAB_G / "lake_dep"
            dep.mkdir(exist_ok=True)
            pq = [P.LH_NOVO / f"{s}.parquet" for s in lote]
            P.esfriar(pq, contexto=f"E6 dep {n_para} r{rep}")

            def _dep():
                for f in pq:
                    shutil.copy2(f, dep / f.name)
                return True
            t_dep, _, c_dep = I.cronometrar(_dep)

            # (1) reconstrução a partir de todos os VCFs per-sample
            gz_re = TRAB_G / f"remerge_N{n_para}.vcf.gz"
            lista = TRAB_G / f"lista_{n_para}.txt"
            lista.write_text("".join(f"{v}\n" for v in vcf_todos))
            m = metodo.get(n_para, "unico")
            P.esfriar(vcf_todos, contexto=f"E6 remerge {n_para} r{rep}")
            if m == "unico":
                t_re, ok_re, c_re = I.cronometrar(lambda: sh_teto(
                    f"bcftools merge -l {lista} -O z -o {gz_re} --threads {I.THREADS_BCF} "
                    f"2>/dev/null && bcftools index -t -f {gz_re} 2>/dev/null"))
                if not ok_re or not I.joint_integro(gz_re):
                    I.log(f"  merge único de {n_para} VCFs falhou ({t_re:.0f}s) — reconstrução "
                          f"deste passo passa a dois níveis", "AVISO")
                    metodo[n_para] = m = "dois_niveis"
                    for p in TRAB_G.glob(f"remerge_N{n_para}*"):
                        p.unlink()
                    P.esfriar(vcf_todos, contexto=f"E6 remerge2 {n_para} r{rep}")
            if m == "dois_niveis":
                t_re, ok_re, c_re = I.cronometrar(lambda: remerge_dois_niveis(vcf_todos, gz_re))
                ok_re = ok_re and I.joint_integro(gz_re)

            # (2) merge no joint: lote vira joint pequeno, depois mescla com a âncora
            gz_lote = TRAB_G / f"lote_{n_para}.vcf.gz"
            gz_casc = TRAB_G / f"cascade_N{n_para}.vcf.gz"
            lista_lote = TRAB_G / f"lote_lista_{n_para}.txt"
            lista_lote.write_text("".join(f"{v}\n" for v in vcf_lote))
            P.esfriar(vcf_lote + [ancora], contexto=f"E6 cascade {n_para} r{rep}")
            t_casc, ok_casc, c_casc = I.cronometrar(lambda: sh_teto(
                f"bcftools merge -l {lista_lote} -O z -o {gz_lote} --threads {I.THREADS_BCF} "
                f"2>/dev/null && bcftools index -t -f {gz_lote} 2>/dev/null "
                f"&& bcftools merge {ancora} {gz_lote} -O z -o {gz_casc} --threads {I.THREADS_BCF} "
                f"2>/dev/null && bcftools index -t -f {gz_casc} 2>/dev/null"))
            ok_casc = ok_casc and I.joint_integro(gz_casc)
            if ok_casc and amostras_do_joint(gz_casc) != ids[:n_para]:
                raise RuntimeError(f"joint N={n_para} com amostras fora de ordem")

            # BCF derivado do joint novo
            bcf = TRAB_G / f"N{n_para}.bcf"
            fonte = gz_casc if ok_casc else gz_re
            P.esfriar([fonte], contexto=f"E6 bcf {n_para} r{rep}")
            t_bcf, ok_bcf, c_bcf = I.cronometrar(lambda: sh_teto(
                f"bcftools view {fonte} -O b -o {bcf} --threads {I.THREADS_BCF} 2>/dev/null "
                f"&& bcftools index -f {bcf} 2>/dev/null"))

            tam = lambda p: p.stat().st_size if p.exists() else 0  # noqa: E731
            w.writerow([I.CAMPANHA, n_de, n_para, len(lote), rep,
                        f"{t_conv:.3f}" if ok_conv else "", f"{t_dep:.3f}",
                        f"{t_re:.3f}" if ok_re else "", m,
                        f"{t_casc:.3f}" if ok_casc else "", f"{t_bcf:.3f}" if ok_bcf else "",
                        tam(gz_casc), tam(bcf),
                        f"{c_conv:.2f}", f"{c_dep:.2f}", f"{c_re:.2f}", f"{c_casc:.2f}",
                        f"{c_bcf:.2f}", I.THREADS_BCF, I.PROCS_CONV,
                        f"{t_anc:.1f}" if rep == 1 else ""])
            fh.flush()
            I.log(f"  E6 N={n_para} r{rep}: parquet conv {t_conv:6.1f}s | dep {t_dep:5.2f}s || "
                  f"re-merge ({m}) {t_re:7.1f}s | cascade {t_casc:7.1f}s | bcf {t_bcf:6.1f}s")
            limpar()
        if ancora is not None:
            for p in (ancora, Path(str(ancora) + ".tbi")):
                p.unlink(missing_ok=True)
    I.log(f"EMENDA 6 CONCLUÍDA — saída em {CSV_G}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
