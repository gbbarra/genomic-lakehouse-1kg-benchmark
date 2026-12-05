"""Diagnóstico da Q5 (só leitura) que cabe na memória em N = 3.202.

O diag_conc.py guardava a lista de portadores de cada alelo e foi morto por falta de memória em
N = 3.202 (20,8 GB, 05/12/2026). Este grava em disco só as chaves dos alelos singleton, em quatro
conjuntos, e compara os conjuntos:

  sd   DuckDB, COUNT(*) = 1                  (regra da consulta medida)
  sdd  DuckDB, COUNT(DISTINCT amostra) = 1   (singleton de fato do lado Parquet)
  so   bcftools, comando original           (junção da Emenda 1b; registro com N_PASS = 1)
  sc   bcftools, comando corrigido          (Emenda 8; portadores reunidos no awk)

Uso: python diag_q5_seguro.py N [threads_duckdb]
"""
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, os.environ["RAIZ"])
import duckdb  # noqa: E402
from scripts import pipeline_noite as P  # noqa: E402
from scripts import v3_util as U  # noqa: E402

n = int(sys.argv[1])
threads = int(sys.argv[2]) if len(sys.argv) > 2 else 8
ids = P.amostras()
alvo = P.JOINT_VCF / f"N{n}.vcf.gz"
D = Path.home() / "strobe_v3" / "diag_q5" / f"N{n}"
D.mkdir(parents=True, exist_ok=True)
AWK = Path.home() / "strobe_v3" / "q5_singletons_chaves.awk"


def etapa(nome, t0):
    print(f"  [{nome}: {time.perf_counter() - t0:.0f} s]", flush=True)


# ------------------------------------------------------------------ DuckDB
t0 = time.perf_counter()
con = duckdb.connect()
con.execute(f"SET threads={threads}")
con.execute("SET memory_limit='6GB'")
con.execute(f"SET temp_directory='{D}/tmp_duckdb'")
con.execute("SET preserve_insertion_order=false")
sub = P._alelos_sub(ids, n)
con.execute(
    # uma só amostra  <=>  MIN(arquivo) = MAX(arquivo): dispensa o COUNT(DISTINCT), que guardaria
    # um conjunto de nomes por alelo (memória demais em N = 3.202)
    f"COPY (SELECT CHROM || ':' || POS || ':' || REF || ':' || alelo AS chave, COUNT(*) AS c, "
    f"1 AS cd FROM ({sub}) GROUP BY CHROM, POS, REF, alelo "
    f"HAVING MIN(filename) = MAX(filename)) TO '{D}/duckdb.tsv' (DELIMITER '\t', HEADER false)")
con.close()
sd, sdd = set(), set()
with open(D / "duckdb.tsv", encoding="utf-8") as f:
    for linha in f:
        chave, c, cd = linha.rstrip("\n").split("\t")
        sdd.add(chave)
        if c == "1":
            sd.add(chave)
etapa("DuckDB", t0)


# ------------------------------------------------------------------ bcftools
def chaves(cmd, saida):
    t = time.perf_counter()
    cmd = U.com_threads_bcftools(cmd, 2)
    r = subprocess.run(["bash", "-o", "pipefail", "-c", f"{cmd} > {saida}"], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"falhou (rc={r.returncode}): {r.stderr[-300:]}")
    with open(saida, encoding="utf-8") as f:
        s = {linha.rstrip("\n") for linha in f}
    etapa(Path(saida).name, t)
    return s


sc = chaves(f"{P.cadeia_norm(str(alvo))} | bcftools query -i 'GT=\"alt\"' "
            f"-f '%CHROM:%POS:%REF:%ALT\\t[%SAMPLE,]\\n' | LC_ALL=C awk -f {AWK}", D / "bcftools_corrigido.txt")
so = chaves(f"{P.cadeia_norm(str(alvo), juntar=True)} | bcftools view -H -G -i 'N_PASS(GT=\"alt\")=1' | "
            "LC_ALL=C awk -F'\\t' '!s[$1 FS $2 FS $4 FS $5]++{print $1\":\"$2\":\"$4\":\"$5}'",
            D / "bcftools_original.txt")


# ------------------------------------------------------------------ comparação
def grupo(chave):
    c = chave.split(":", 1)[0]
    return c if c in ("chrX", "chrY", "chrM") else "autossomos"


def mostra(titulo, conj, limite=12):
    print(f"   {titulo}: {len(conj)}  por cromossomo: {dict(Counter(map(grupo, conj)))}")
    for k in sorted(conj)[:limite]:
        print(f"      {k[:90]}")


assert sd <= sdd
print(f"N={n}")
print(f"singletons | DuckDB COUNT(*): {len(sd)} | DuckDB COUNT(DISTINCT): {len(sdd)} | "
      f"bcftools original: {len(so)} | bcftools corrigido: {len(sc)}")

print("A. Comparação medida na campanha (DuckDB COUNT(*) x bcftools original)")
muda = sd ^ so
print(f"   só DuckDB {len(sd - so)} | só bcftools {len(so - sd)} | mudam de status {len(muda)} | "
      f"líquido {len(sd) - len(so):+d}")
dobro = {k for k in muda if k in sdd and k not in sd}
perdido = {k for k in muda if k not in dobro and k in sc and k not in so}
amais = {k for k in muda if k not in dobro and k in so and k not in sc}
resto = muda - dobro - perdido - amais
mostra("DuckDB contou duas linhas da mesma amostra (singleton de fato, fora do COUNT(*) = 1)", dobro)
mostra("bcftools original perdeu (singleton no comando corrigido, não no original)", perdido)
mostra("bcftools original contou a mais (singleton no original, não no corrigido)", amais)
mostra("representação diferente entre os lados (aparece uma vez de cada lado)", resto, limite=40)

print("B. Depois da Emenda 8 (bcftools corrigido)")
print(f"   DuckDB COUNT(*) x corrigido: só DuckDB {len(sd - sc)} | só bcftools {len(sc - sd)} | "
      f"líquido {len(sd) - len(sc):+d}")
print(f"   DuckDB COUNT(DISTINCT) x corrigido: só DuckDB {len(sdd - sc)} | só bcftools {len(sc - sdd)} | "
      f"líquido {len(sdd) - len(sc):+d}")
mostra("só DuckDB COUNT(DISTINCT)", sdd - sc, limite=40)
mostra("só bcftools corrigido", sc - sdd, limite=40)

# ------------------------------------------------------------------ resumo em arquivo
import csv  # noqa: E402

linhas = [("duckdb_count_estrela", len(sd)), ("duckdb_count_distinct", len(sdd)),
          ("bcftools_original", len(so)), ("bcftools_corrigido", len(sc)),
          ("orig_so_duckdb", len(sd - so)), ("orig_so_bcftools", len(so - sd)), ("orig_mudam", len(muda)),
          ("orig_duckdb_duas_linhas", len(dobro)), ("orig_bcftools_perdeu", len(perdido)),
          ("orig_bcftools_a_mais", len(amais)), ("orig_representacao", len(resto)),
          ("corr_so_duckdb_estrela", len(sd - sc)), ("corr_so_bcftools_estrela", len(sc - sd)),
          ("corr_so_duckdb_distinct", len(sdd - sc)), ("corr_so_bcftools_distinct", len(sc - sdd))]
for nome, conj in (("orig_duckdb_duas_linhas", dobro), ("orig_bcftools_perdeu", perdido),
                   ("orig_bcftools_a_mais", amais), ("orig_representacao", resto)):
    cont = Counter(map(grupo, conj))
    linhas += [(f"{nome}_{g}", cont.get(g, 0)) for g in ("autossomos", "chrX", "chrY", "chrM")]
with open(D / "resumo.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["N", "metrica", "valor"])
    w.writerows((n, m, v) for m, v in linhas)
for nome, conj in (("orig_duckdb_duas_linhas", dobro), ("orig_bcftools_perdeu", perdido),
                   ("orig_bcftools_a_mais", amais), ("orig_representacao", resto),
                   ("corr_so_duckdb_distinct", sdd - sc), ("corr_so_bcftools_distinct", sc - sdd)):
    (D / f"{nome}.txt").write_text("".join(k + "\n" for k in sorted(conj)), encoding="utf-8")
print(f"resumo em {D}/resumo.csv")
