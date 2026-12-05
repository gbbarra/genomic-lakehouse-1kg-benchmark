#!/usr/bin/env python
"""Preparação dos dados da campanha v3 (fase 0). Etapas: ordem, layout, joints.

    python scripts/preparar_v3.py ordem    # ordem estratificada e aninhada das amostras
    python scripts/preparar_v3.py layout   # estrutura de diretórios que o pipeline espera
    python scripts/preparar_v3.py joints   # joint VCF.gz e joint BCF para cada escala

Lê os VCFs por amostra ORIGINAIS (emenda 1: a normalização vai para as consultas).
Escreve só dentro de DESTINO (~/strobe_v3/dados_v3 por padrão) e nunca em /mnt.
"""
import csv
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scripts.v3_util import blocos, ordem_estratificada, verificar_composicao  # noqa: E402

V3 = Path.home() / "strobe_v3"
ORIGEM_VCF = V3 / "dados" / "vcf_exome"
META = V3 / "dados" / "meta"
DESTINO = Path(os.environ.get("DESTINO", str(V3 / "dados_v3")))
RAW = DESTINO / "1kg_3202_benchmark"
INC = RAW / "incremental_25"
REGISTRO = DESTINO / "preparo"
ESCALAS = [int(x) for x in os.environ.get("ESCALAS", "100,250,500,1000,2000,3202").split(",")]
SEMENTE = int(os.environ.get("SEMENTE", "20261130"))
THREADS = int(os.environ.get("THREADS_PREPARO", "16"))


def log(msg):
    linha = f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {msg}"
    print(linha, flush=True)
    REGISTRO.mkdir(parents=True, exist_ok=True)
    with open(REGISTRO / "preparo.log", "a") as f:
        f.write(linha + "\n")


def seguro(p: Path) -> Path:
    p = Path(p).resolve()
    if str(p).startswith("/mnt/"):
        raise RuntimeError(f"BLOQUEADO: escrita em disco do Windows/SSD: {p}")
    if not str(p).startswith(str(DESTINO.resolve())):
        raise RuntimeError(f"BLOQUEADO: escrita fora de {DESTINO}: {p}")
    return p


def populacoes():
    with open(META / "populations.tsv") as f:
        return {r["sample_id"]: r["superpopulation"] for r in csv.DictReader(f, delimiter="\t")}


def etapa_ordem():
    sp_de = populacoes()
    com_vcf = {p.name.replace(".exome.vcf.gz", "") for p in ORIGEM_VCF.glob("*.exome.vcf.gz")}
    faltam = set(sp_de) - com_vcf
    if faltam:
        raise SystemExit(f"{len(faltam)} amostras sem VCF: {sorted(faltam)[:5]}")
    grupos = {}
    for sid, sp in sp_de.items():
        grupos.setdefault(sp, []).append(sid)
    ordem = ordem_estratificada(grupos, ESCALAS, SEMENTE)
    tabela = verificar_composicao(ordem, sp_de, ESCALAS)
    RAW.mkdir(parents=True, exist_ok=True)
    seguro(RAW / "samples_3202.txt").write_text("\n".join(ordem) + "\n")
    with open(seguro(REGISTRO / "composicao.csv"), "w", newline="") as f:
        w = csv.writer(f)
        sps = sorted(next(iter(tabela.values())))
        w.writerow(["N", *sps, "semente"])
        for n, cont in tabela.items():
            w.writerow([n, *[cont[s] for s in sps], SEMENTE])
    for n, cont in tabela.items():
        log(f"N={n}: {cont}")
    log(f"ordem gravada: {len(ordem)} amostras, semente {SEMENTE}")


def etapa_layout():
    INC.mkdir(parents=True, exist_ok=True)
    (INC / "joint_vcfgz").mkdir(exist_ok=True)
    (INC / "joint_bcf").mkdir(exist_ok=True)
    link = RAW / "dragen_v44_exome"
    if not link.exists():
        link.symlink_to(ORIGEM_VCF, target_is_directory=True)
    for nome, dest in (("populations.tsv", RAW / "populations.tsv"),
                       ("panel_cancer.bed", INC / "panel_cancer.bed")):
        seguro(dest).write_bytes((META / nome).read_bytes())
    log("layout pronto: " + ", ".join(str(p.relative_to(DESTINO)) for p in sorted(RAW.rglob("*"))
                                       if p.is_file() or p.is_symlink()))


def _rodar(cmd):
    t0 = time.perf_counter()
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"falhou ({r.returncode}): {cmd[:120]}\n{r.stderr[-800:]}")
    return time.perf_counter() - t0


BLOCO = int(os.environ.get("BLOCO", "50"))
THREADS_MERGE = int(os.environ.get("THREADS_MERGE", "4"))


def _merge(entradas, saida, lista=None):
    """bcftools merge de poucas entradas, com índice e verificação de integridade BGZF."""
    from scripts.ingestao import joint_integro
    if lista is not None:
        lista.write_text("".join(f"{e}\n" for e in entradas))
        fonte = f"-l {lista}"
    else:
        fonte = " ".join(str(e) for e in entradas)
    t = _rodar(f"bcftools merge {fonte} --threads {THREADS_MERGE} -Oz -o {saida} 2>/dev/null "
               f"&& bcftools index -t -f {saida}")
    if not joint_integro(saida):
        raise RuntimeError(f"joint truncado: {saida}")
    return t


def _arvore(blocos_vcf, destino, trab):
    """Junta os blocos dois a dois, nível a nível, até sobrar um; preserva a ordem das amostras.

    O merge de muitas entradas de uma vez esgota a memória (250 entradas passaram de 24 GB
    em 2026-11-30; a v2 registrou 7 GB com 900). Duas entradas por vez mantêm o pico baixo.
    """
    nivel, atual, t_total = 0, list(blocos_vcf), 0.0
    while len(atual) > 1:
        nivel += 1
        prox = []
        for i, par in enumerate(blocos(atual, 2)):
            if len(par) == 1:
                prox.append(par[0])
                continue
            saida = seguro(trab / f"nivel{nivel}_{i:03d}.vcf.gz")
            t_total += _merge(par, saida)
            prox.append(saida)
        atual = prox
    Path(atual[0]).replace(destino)
    Path(str(atual[0]) + ".tbi").replace(Path(str(destino) + ".tbi"))
    return t_total


def etapa_joints():
    ordem = (RAW / "samples_3202.txt").read_text().split()
    trab = seguro(REGISTRO / "blocos")
    trab.mkdir(parents=True, exist_ok=True)
    # nível 0: blocos de BLOCO amostras na ordem estratificada, compartilhados por todas as
    # escalas (as subcoortes são aninhadas e as escalas são múltiplas do bloco, salvo 3.202)
    vcf_blocos, t_blocos = [], 0.0
    for i, ids in enumerate(blocos(ordem, BLOCO)):
        b = seguro(trab / f"bloco_{i:03d}.vcf.gz")
        from scripts.ingestao import joint_integro
        if not joint_integro(b):
            t_blocos += _merge([f"{ORIGEM_VCF}/{s}.exome.vcf.gz" for s in ids], b,
                               lista=seguro(trab / f"bloco_{i:03d}.txt"))
        vcf_blocos.append(b)
    log(f"{len(vcf_blocos)} blocos de {BLOCO} amostras prontos ({t_blocos:.0f}s)")
    linhas = []
    for n in ESCALAS:
        jv = seguro(INC / "joint_vcfgz" / f"N{n}.vcf.gz")
        jb = seguro(INC / "joint_bcf" / f"N{n}.bcf")
        if jb.exists() and Path(str(jb) + ".csi").exists():
            log(f"N={n}: já existe, pulando")
            continue
        if n % BLOCO and n != len(ordem):
            raise ValueError(f"escala {n} não é múltipla do bloco {BLOCO}")
        k = -(-n // BLOCO)
        trab_n = seguro(trab / f"arvore_N{n}")
        trab_n.mkdir(exist_ok=True)
        t_merge = _arvore(vcf_blocos[:k], jv, trab_n)
        for p in trab_n.glob("*"):
            p.unlink()
        trab_n.rmdir()
        t_bcf = _rodar(f"bcftools view --threads {THREADS} -Ob -o {jb} {jv} "
                       f"&& bcftools index -f --threads {THREADS} {jb}")
        sitios = subprocess.run(["bcftools", "index", "-n", str(jv)], capture_output=True,
                                text=True).stdout.strip()
        linhas.append([n, f"{t_merge:.1f}", f"{t_bcf:.1f}", jv.stat().st_size, jb.stat().st_size, sitios])
        log(f"N={n}: merge {t_merge:.0f}s, bcf {t_bcf:.0f}s, {sitios} sítios, "
            f"{jv.stat().st_size/1e9:.3f} GB vcf.gz / {jb.stat().st_size/1e9:.3f} GB bcf")
    arq = seguro(REGISTRO / "joints.csv")
    novo = not arq.exists()
    with open(arq, "a", newline="") as f:
        w = csv.writer(f)
        if novo:
            w.writerow(["N", "merge_s", "bcf_s", "joint_vcfgz_bytes", "joint_bcf_bytes", "sitios"])
        w.writerows(linhas)


if __name__ == "__main__":
    etapas = {"ordem": etapa_ordem, "layout": etapa_layout, "joints": etapa_joints}
    for e in sys.argv[1:] or ["ordem", "layout", "joints"]:
        log(f"=== etapa {e}")
        etapas[e]()
