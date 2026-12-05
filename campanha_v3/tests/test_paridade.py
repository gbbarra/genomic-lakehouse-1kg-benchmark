#!/usr/bin/env python
"""
SUÍTE DE VALIDAÇÃO — o benchmark está medindo o que diz medir?

Roda ANTES das medições. Se falhar, o pipeline PARA: medir sobre dados que não
satisfazem as premissas produz números sem sentido — foi assim que a campanha v1
publicou uma razão de compactação que comparava 12 colunas contra 48 campos.

TESTES
  T1 paridade de campos   — o Parquet expõe os mesmos campos do VCF de origem?
  T2 paridade de linhas   — mesmo número de variantes por amostra?
  T3 round-trip de valores— os valores conferem, variante a variante, por amostragem?
  T4 integridade da coorte— 3.202 amostras distintas, sem duplicata, sem faltante?
  T5 sanidade dos joints  — os joints das escalas existem, com índice, e crescem com N?
  T6 não-degenerado       — nenhum Parquet vazio ou truncado?

Somente leitura sobre o SSD. Uso:
    python tests/test_paridade.py            # todos
    python tests/test_paridade.py --amostras 20
"""
import os
import random
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq

RAIZ = Path(os.environ.get("RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(RAIZ))
# Os caminhos vêm do pipeline, não são redeclarados aqui. Estavam fixos no SSD
# externo, que desde 2026-08-05 viaja com o autor: a suíte encontrava zero amostras
# e reprovava, parando a campanha inteira na fase 2 com a mensagem "Nenhum Parquet
# convertido encontrado" — que descreve o sintoma, não a causa. Duas declarações do
# mesmo caminho é uma a mais.
from scripts import pipeline_noite as P  # noqa: E402

LH_NOVO = P.LH_NOVO
RAW = P.RAW
VCF_DIR = P.VCF_DIR
JOINT_VCF = P.JOINT_VCF
JOINT_BCF = P.JOINT_BCF
SAMPLES = P.SAMPLES
ESCALAS = P.ESCALAS
LIMITE_AMOSTRAS = P.LIMITE_AMOSTRAS

N_AMOSTRAS = 10
if "--amostras" in sys.argv:
    N_AMOSTRAS = int(sys.argv[sys.argv.index("--amostras") + 1])

falhas, avisos = [], []


def ok(t, msg):
    print(f"  ✓ {t}: {msg}")


def fail(t, msg):
    falhas.append(f"{t}: {msg}")
    print(f"  ✗ {t}: {msg}")


def warn(t, msg):
    avisos.append(f"{t}: {msg}")
    print(f"  ! {t}: {msg}")


def campos_vcf(vcf):
    """(info_ids, format_ids) declarados no cabeçalho do VCF."""
    h = subprocess.run(["bcftools", "view", "-h", str(vcf)],
                       capture_output=True, text=True).stdout
    info, fmt = set(), set()
    for l in h.splitlines():
        if l.startswith("##INFO=<ID="):
            info.add(l.split("ID=", 1)[1].split(",")[0])
        elif l.startswith("##FORMAT=<ID="):
            fmt.add(l.split("ID=", 1)[1].split(",")[0])
    return info, fmt


def amostras():
    if SAMPLES.exists():
        return [s.strip() for s in SAMPLES.read_text().splitlines() if s.strip()]
    return sorted(p.name.replace(".exome.vcf.gz", "")
                  for p in VCF_DIR.glob("*.exome.vcf.gz") if not p.name.startswith("._"))


def main():
    print("=" * 74)
    print("SUÍTE DE VALIDAÇÃO DO PROTOCOLO — STROBE v2")
    print("=" * 74)

    ids = amostras()
    if LIMITE_AMOSTRAS:
        ids = ids[:LIMITE_AMOSTRAS]
    if not LH_NOVO.exists():
        print(f"\nParquet reconvertido ausente ({LH_NOVO}) — rode a fase 1 antes.")
        return 1
    convertidos = {p.stem for p in LH_NOVO.glob("*.parquet")}
    alvo = [s for s in ids if s in convertidos]
    if not alvo:
        print("\nNenhum Parquet convertido encontrado.")
        return 1
    random.seed(42)  # determinístico: mesma amostragem a cada execução
    sel = random.sample(alvo, min(N_AMOSTRAS, len(alvo)))

    # ---------------------------------------------------------------- T1
    print(f"\nT1 — PARIDADE DE CAMPOS (Parquet vs VCF), {len(sel)} amostras")
    for s in sel[:3]:
        vcf = VCF_DIR / f"{s}.exome.vcf.gz"
        if not vcf.exists():
            fail("T1", f"{s}: VCF de origem ausente")
            continue
        info, fmt = campos_vcf(vcf)
        cols = set(pq.ParquetFile(LH_NOVO / f"{s}.parquet").schema_arrow.names)
        falta_i = {i for i in info if f"INFO_{i}" not in cols}
        falta_f = {f for f in fmt if f"FMT_{f}" not in cols and f != "GT"}
        if "GT" not in cols:
            falta_f.add("GT")
        if falta_i or falta_f:
            fail("T1", f"{s}: campos do VCF ausentes no Parquet — "
                       f"INFO {sorted(falta_i)} FORMAT {sorted(falta_f)}")
        else:
            ok("T1", f"{s}: {len(info)} INFO + {len(fmt)} FORMAT presentes "
                     f"({len(cols)} colunas no Parquet)")

    # ---------------------------------------------------------------- T2
    print(f"\nT2 — PARIDADE DE LINHAS (variantes por amostra)")
    for s in sel[:5]:
        vcf = VCF_DIR / f"{s}.exome.vcf.gz"
        if not vcf.exists():
            continue
        r = subprocess.run(f"bcftools view -H {vcf} | wc -l", shell=True,
                           capture_output=True, text=True)
        n_vcf = int(r.stdout.strip() or 0)
        n_pq = pq.ParquetFile(LH_NOVO / f"{s}.parquet").metadata.num_rows
        if n_vcf != n_pq:
            fail("T2", f"{s}: VCF tem {n_vcf} variantes, Parquet tem {n_pq}")
        else:
            ok("T2", f"{s}: {n_pq} variantes em ambos")

    # ---------------------------------------------------------------- T3
    print(f"\nT3 — ROUND-TRIP DE VALORES (amostragem de variantes)")
    for s in sel[:2]:
        vcf = VCF_DIR / f"{s}.exome.vcf.gz"
        if not vcf.exists():
            continue
        r = subprocess.run(
            f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n' {vcf} | head -200",
            shell=True, capture_output=True, text=True)
        ref = [l.split("\t") for l in r.stdout.strip().split("\n") if l]
        t = pq.read_table(LH_NOVO / f"{s}.parquet",
                          columns=["CHROM", "POS", "REF", "ALT", "GT"]).to_pydict()
        div = 0
        for i, linha in enumerate(ref[:200]):
            if i >= len(t["POS"]):
                break
            if (str(t["CHROM"][i]) != linha[0] or str(t["POS"][i]) != linha[1]
                    or str(t["REF"][i]) != linha[2] or str(t["GT"][i]) != linha[4]):
                div += 1
        if div:
            fail("T3", f"{s}: {div}/200 variantes divergem entre VCF e Parquet")
        else:
            ok("T3", f"{s}: 200/200 variantes conferem (CHROM/POS/REF/GT)")

    # ---------------------------------------------------------------- T4
    print(f"\nT4 — INTEGRIDADE DA COORTE")
    if len(ids) != len(set(ids)):
        fail("T4", f"há duplicatas na lista de amostras ({len(ids)} itens, "
                   f"{len(set(ids))} distintos)")
    else:
        ok("T4", f"{len(ids)} identificadores distintos, sem duplicata")
    faltando = [s for s in ids if s not in convertidos]
    if faltando:
        fail("T4", f"{len(faltando)} amostras sem Parquet (ex.: {faltando[:5]})")
    else:
        ok("T4", f"todas as {len(ids)} amostras têm Parquet convertido")

    # ---------------------------------------------------------------- T5
    print(f"\nT5 — SANIDADE DOS JOINTS")
    tam_ant = 0
    for n in ESCALAS:
        jv, jb = JOINT_VCF / f"N{n}.vcf.gz", JOINT_BCF / f"N{n}.bcf"
        if not jv.exists() or not jb.exists():
            fail("T5", f"N={n}: joint ausente (vcfgz={jv.exists()} bcf={jb.exists()})")
            continue
        idx = (JOINT_VCF / f"N{n}.vcf.gz.tbi").exists() or (JOINT_VCF / f"N{n}.vcf.gz.csi").exists()
        if not idx:
            warn("T5", f"N={n}: joint VCF.gz sem índice — Q1/Q2 seriam injustas com bcftools")
        t = jv.stat().st_size
        if t <= tam_ant:
            fail("T5", f"N={n}: joint não cresce com N ({t} <= {tam_ant})")
        else:
            ok("T5", f"N={n}: joint {t/1e9:.2f} GB, índice {'sim' if idx else 'NÃO'}")
        tam_ant = t

    # ---------------------------------------------------------------- T6
    print(f"\nT6 — PARQUETS NÃO-DEGENERADOS")
    vazios = [p.name for p in LH_NOVO.glob("*.parquet") if p.stat().st_size < 1000]
    if vazios:
        fail("T6", f"{len(vazios)} Parquets suspeitos de truncamento (ex.: {vazios[:5]})")
    else:
        ok("T6", f"nenhum Parquet abaixo de 1 kB entre {len(convertidos)} arquivos")

    # ---------------------------------------------------------------- resumo
    print("\n" + "=" * 74)
    if falhas:
        print(f"RESULTADO: {len(falhas)} FALHA(S) — medições bloqueadas")
        for f in falhas:
            print(f"  ✗ {f}")
    else:
        print("RESULTADO: TODOS OS TESTES PASSARAM — protocolo validado")
    if avisos:
        print(f"\n{len(avisos)} aviso(s):")
        for a in avisos:
            print(f"  ! {a}")
    print("=" * 74)
    return 1 if falhas else 0


if __name__ == "__main__":
    sys.exit(main())
