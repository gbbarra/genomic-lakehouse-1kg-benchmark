"""Checks Supplementary File S1 against the answers recorded in the campaign.

Runs inside the campaign environment (WSL) and only reads it: takes the SQL statements, the bcftools
commands and the two programs exactly as printed in the supplement, puts the real paths back for the
smallest cohort (N = 100), runs them and compares each answer with the one recorded in the result
files (equivalencia.csv, bcftools_raw.csv, bcftools_raw_q5c2.csv). Temporary files go to /tmp.

Usage (from WSL):  bash ~/strobe_v3/gerar_s1.sh <this file> <Supplementary_File_S1_Queries.md>
"""
import csv
import os
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, os.environ["RAIZ"])
import duckdb  # noqa: E402
from scripts import pipeline_noite as P  # noqa: E402

MD = Path(sys.argv[1])
DADOS = MD.parent.parent / "dados_v3_previa"
N = 100
TMP = Path("/tmp/s1_conferencia")
TMP.mkdir(exist_ok=True)
CHAVE = {"Q1": "Q1_brca1", "Q2": "Q2_panel", "Q3": "Q3_hom_alt", "Q4": "Q4_carriers", "Q5": "Q5_singletons",
         "Q6": "Q6_per_sample", "Q7": "Q7_pop_join", "Q8": "Q8_high_vaf", "Q9": "Q9_sex_check_x",
         "Q10": "Q10_idr_baf", "Q11": "Q11_pop_freq"}

# ------------------------------------------------------------------ blocks of the supplement
blocos, q, par = [], None, ""
linhas = MD.read_text(encoding="utf-8").split("\n")
i = 0
while i < len(linhas):
    l = linhas[i]
    m = re.match(r"^### (Q\d+)\.", l)
    if m:
        q = m.group(1)
    elif l.startswith("## "):
        q = None
    if l.startswith("```"):
        j, codigo = i + 1, []
        while not linhas[j].startswith("```"):
            codigo.append(linhas[j])
            j += 1
        blocos.append((q, l[3:].strip(), par, "\n".join(codigo)))
        i = j
    elif l.strip():
        par = l
    i += 1

(TMP / "q5_singletons.awk").write_text([b for b in blocos if b[1] == "awk"][0][3] + "\n")
(TMP / "q10_idr.py").write_text([b for b in blocos if b[1] == "python"][0][3] + "\n")

# ------------------------------------------------------------------ real paths for N = 100
ids = P.amostras()[:N]
grupos = {}
for l in P.POP.read_text().splitlines()[1:]:
    c = l.split("\t")
    if c[0] in set(ids):
        grupos.setdefault(c[2], []).append(c[0])
for sp, membros in grupos.items():
    texto = "\n".join(membros) + "\n"
    oficial = P.SAIDA / "superpop" / f"{sp}.N{N}.txt"
    assert oficial.read_text() == texto, f"list of {sp} differs from the one of the campaign"
    (TMP / f"samples_{sp}.txt").write_text(texto)
assert sorted(grupos) == ["AFR", "AMR", "EAS", "EUR", "SAS"], sorted(grupos)

TROCAS = [("<parquet_files>", "[" + ",".join(f"'{P.LH_NOVO}/{s}.parquet'" for s in ids) + "]"),
          ("<joint>", str(P.JOINT_VCF / f"N{N}.vcf.gz")),
          ("<reference.fa>", str(P.REF_FA)),
          ("<panel.bed>", str(P.PANEL_BED)),
          ("<populations.tsv>", str(P.POP)),
          ("python q10_idr.py", f"{sys.executable} {TMP}/q10_idr.py"),
          ("q5_singletons.awk", f"{TMP}/q5_singletons.awk")]
TROCAS += [(f"<samples_{sp}.txt>", str(TMP / f"samples_{sp}.txt")) for sp in grupos]


def real(texto):
    for de, para in TROCAS:
        texto = texto.replace(de, para)
    assert "<" not in re.sub(r"'[^']*'", "", texto).replace("<=", "").replace("<>", "").replace(" < ", ""), texto[:200]
    return texto


# ------------------------------------------------------------------ recorded answers
eq = {r["query"]: r for r in csv.DictReader(open(DADOS / "equivalencia.csv", encoding="utf-8"))
      if r["N"] == str(N)}
q5_corr = {r["result_count"] for r in csv.DictReader(open(DADOS / "bcftools_raw_q5c2.csv", encoding="utf-8"))
           if r["N"] == str(N) and r["query"] == "Q5_singletons" and r["backend"] == "vcfgz"}
q5_orig = {r["result_count"] for r in csv.DictReader(open(DADOS / "bcftools_raw.csv", encoding="utf-8"))
           if r["N"] == str(N) and r["query"] == "Q5_singletons" and r["backend"] == "vcfgz"}
assert len(q5_corr) == 1 and len(q5_orig) == 1, (q5_corr, q5_orig)

# ------------------------------------------------------------------ run and compare
print(f"Supplementary File S1 run as printed, N = {N}, joint VCF.gz")
ok = total = 0
for q, lingua, par, codigo in blocos:
    if q is None or lingua not in ("sql", "bash"):
        continue
    chave = CHAVE[q]
    t0 = time.perf_counter()
    if lingua == "sql":
        con = duckdb.connect()
        con.execute(f"SET memory_limit='{P.MEM}'")
        con.execute(f"SET threads={P.THREADS}")
        con.execute(f"SET temp_directory='{TMP}/tmp_duckdb'")
        con.execute("SET preserve_insertion_order=false")
        valor = int(con.execute(real(codigo)).fetchone()[0])
        con.close()
        lado, esperado = "DuckDB", int(eq[chave]["duckdb_count"])
    else:
        r = subprocess.run(["bash", "-o", "pipefail", "-c", real(codigo)], capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f"{q} bcftools failed (rc={r.returncode}): {r.stderr[-300:]}")
        valor = int(r.stdout.strip().split("\n")[-1])
        if chave == "Q5_singletons" and "first written" in par:
            lado, esperado = "bcftools, first command", int(q5_orig.pop())
        elif chave == "Q5_singletons":
            lado, esperado = "bcftools, reported command", int(q5_corr.pop())
        else:
            lado, esperado = "bcftools", int(eq[chave]["bcftools_vcfgz"])
    total += 1
    ok += valor == esperado
    print(f"{q:>3s}  {lado:27s} answer {valor:>9,d}  recorded {esperado:>9,d}  "
          f"{'same' if valor == esperado else 'DIFFERENT'}  ({time.perf_counter() - t0:.1f} s)", flush=True)
print(f"{ok}/{total} answers equal to those recorded in the campaign")
sys.exit(0 if ok == total else 1)
