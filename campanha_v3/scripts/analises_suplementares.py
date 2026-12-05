"""Supplementary analyses on the Parquet lakehouse, by superpopulation (items A1, A2, A4).

Answers only what the genotype data settles on its own, with no external annotation:

  A1  share of SNV / insertion / deletion / MNV alleles per group, and Ti/Tv per group
  A2  indel length distribution per group, and the share whose length is a multiple of 3
      (a LENGTH property, not a frameshift call: there is no transcript model here)
  A4  alleles carried by exactly one sample ("singletons"), per group, raw and after
      down-sampling every group to the size of the smallest one

Allele unit and genotype rules are the ones used in the benchmark (scripts/queries.py and
scripts/v3_util.sql_alelo_minimo): one row per (CHROM, POS, REF, allele) in minimal
representation, a carrier being any genotype with a non-reference allele (hemizygous included).

Writes resultados/supl_*.csv. Do NOT run while a timed phase is running.

Usage (inside codigo/, env strobe3):
    python scripts/analises_suplementares.py [--n N] [--threads 16] [--memoria 12GB]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from scripts.queries import _ALELOS, _amostra, _lista  # noqa: E402
from scripts.v3_util import sql_alelo_minimo  # noqa: E402

# one row per (variant, carried allele index, file), as in _alelos_sub of the benchmark
NAO_REF = r"regexp_matches(GT, '(^|[/|])[1-9]')"
CLASSE = ("CASE WHEN len(REF) = 1 AND len(alelo) = 1 THEN 'SNV' "
          "WHEN len(alelo) > len(REF) THEN 'insercao' "
          "WHEN len(REF) > len(alelo) THEN 'delecao' ELSE 'MNV' END")
TRANSICAO = "(REF || alelo) IN ('AG', 'GA', 'CT', 'TC')"


def sql_alelos_por_amostra(parquets: list[str]) -> str:
    """One row per (variant, carried allele, file).

    Two kinds of record are left out, for the same reasons as in analises_posicionais.py:
    the `*` placeholder is a spanning deletion, not an allele of its own (and, being one
    character long, it would otherwise be counted as an SNV and as a transversion); and DRAGEN's
    dedicated callers (cyp2d6, gba, cyp21a2, hba) emit a second record at positions the standard
    caller already covers.
    """
    bruto = (
        "SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename "
        "FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter("
        "list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), "
        "i -> i IS NOT NULL AND i >= 1))) AS idx "
        f"FROM read_parquet({_lista(parquets)}, filename=true) "
        f"WHERE {NAO_REF} AND INFO_TargetedCaller IS NULL) "
        "WHERE idx <= len(string_split(ALT, ',')) AND string_split(ALT, ',')[idx] <> '*'"
    )
    return sql_alelo_minimo(bruto, ["filename"])


def main() -> None:
    import duckdb

    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=0, help="first N samples of the stratified order (0 = all)")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--memoria", default="12GB")
    ap.add_argument("--parquet", type=Path, default=RAIZ / "parquet_full")
    ap.add_argument("--pop", type=Path, default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "populations.tsv")
    ap.add_argument("--amostras", type=Path,
                    default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "samples_3202.txt")
    ap.add_argument("--saida", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--tmp", type=Path, default=RAIZ / "tmp_duckdb")
    a = ap.parse_args()

    ids = ([s.strip() for s in a.amostras.read_text().splitlines() if s.strip()]
           if a.amostras.exists() else sorted(p.stem for p in a.parquet.glob("*.parquet")))
    if a.n:
        ids = ids[: a.n]
    pq = [str(a.parquet / f"{s}.parquet") for s in ids]
    faltam = [p for p in pq if not Path(p).exists()]
    assert not faltam, f"{len(faltam)} Parquet files missing, e.g. {faltam[:3]}"

    pop = {r["sample_id"]: r for r in csv.DictReader(open(a.pop, encoding="utf-8"), delimiter="\t")}
    sp_de = {s: pop[s]["superpopulation"] for s in ids if s in pop}
    assert len(sp_de) == len(ids), "sample without superpopulation"
    grupos = sorted(set(sp_de.values()))
    # down-sampling for A4: the first k samples of each group, k = size of the smallest group,
    # in the stratified campaign order (fixed seed), so group size stops driving the comparison
    por_grupo: dict[str, list[str]] = {g: [] for g in grupos}
    for s in ids:
        por_grupo[sp_de[s]].append(s)
    k = min(len(v) for v in por_grupo.values())
    sub = {s for g in grupos for s in por_grupo[g][:k]}

    a.tmp.mkdir(parents=True, exist_ok=True)
    a.saida.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute(f"SET threads = {a.threads}")
    con.execute(f"SET memory_limit = '{a.memoria}'")
    con.execute(f"SET temp_directory = '{a.tmp}'")
    con.execute("CREATE TABLE amostra_sp(amostra VARCHAR, sp VARCHAR, no_subconjunto BOOLEAN)")
    con.executemany("INSERT INTO amostra_sp VALUES (?, ?, ?)",
                    [(s, sp_de[s], s in sub) for s in ids])

    t0 = time.perf_counter()
    # one row per (allele, sample): the rare duplicate representation inside one sample is
    # collapsed by DISTINCT, never by COUNT(DISTINCT), which is orders of magnitude slower here
    con.execute(f"""
        CREATE TABLE alelo_grupo AS
        SELECT x.CHROM, x.POS, x.REF, x.alelo, s.sp,
               COUNT(*) AS portadores,
               COUNT(*) FILTER (WHERE s.no_subconjunto) AS portadores_sub
        FROM (SELECT DISTINCT v.CHROM, v.POS, v.REF, v.alelo,
                     regexp_extract(v.filename, '/([^/]+)[.]parquet$', 1) AS amostra
              FROM ({sql_alelos_por_amostra(pq)}) v) x
        JOIN amostra_sp s ON x.amostra = s.amostra
        GROUP BY 1, 2, 3, 4, 5""")
    seg = time.perf_counter() - t0

    def grava(nome, cabecalho, linhas):
        with open(a.saida / nome, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(cabecalho)
            w.writerows(linhas)

    sufixo = f"_N{a.n}" if a.n else ""
    tam = {g: len(por_grupo[g]) for g in grupos}

    # ---- A1: allele classes and Ti/Tv per group
    grava(f"supl_espectro{sufixo}.csv", ["sp", "n_amostras", "classe", "n_alelos"],
          [[r[0], tam[r[0]], r[1], r[2]] for r in con.execute(
              f"SELECT sp, {CLASSE} AS classe, COUNT(*) FROM alelo_grupo GROUP BY 1, 2 ORDER BY 1, 2").fetchall()])
    grava(f"supl_titv{sufixo}.csv", ["sp", "n_amostras", "transicoes", "transversoes"],
          [[r[0], tam[r[0]], r[1], r[2]] for r in con.execute(
              f"SELECT sp, COUNT(*) FILTER (WHERE {TRANSICAO}), COUNT(*) FILTER (WHERE NOT ({TRANSICAO})) "
              f"FROM alelo_grupo WHERE len(REF) = 1 AND len(alelo) = 1 GROUP BY 1 ORDER BY 1").fetchall()])

    # ---- A2: indel length per group (negative = deletion), and length multiple of 3
    grava(f"supl_indel_tamanho{sufixo}.csv", ["sp", "tamanho_pb", "n_alelos"],
          con.execute("""
              SELECT sp, len(alelo) - len(REF) AS tamanho, COUNT(*) FROM alelo_grupo
              WHERE len(REF) <> len(alelo) GROUP BY 1, 2 ORDER BY 1, 2""").fetchall())
    grava(f"supl_indel_mult3{sufixo}.csv", ["sp", "classe", "multiplo_de_3", "n_alelos"],
          con.execute("""
              SELECT sp, CASE WHEN len(alelo) > len(REF) THEN 'insercao' ELSE 'delecao' END,
                     abs(len(alelo) - len(REF)) % 3 = 0, COUNT(*) FROM alelo_grupo
              WHERE len(REF) <> len(alelo) GROUP BY 1, 2, 3 ORDER BY 1, 2, 3""").fetchall())

    # ---- A4: alleles carried by exactly one sample, raw and down-sampled to k per group
    grava(f"supl_singletons{sufixo}.csv",
          ["sp", "n_amostras", "n_alelos", "n_singletons", "n_amostras_sub", "n_alelos_sub", "n_singletons_sub"],
          [[r[0], tam[r[0]], r[1], r[2], k, r[3], r[4]] for r in con.execute("""
              SELECT sp, COUNT(*), COUNT(*) FILTER (WHERE portadores = 1),
                     COUNT(*) FILTER (WHERE portadores_sub >= 1),
                     COUNT(*) FILTER (WHERE portadores_sub = 1)
              FROM alelo_grupo GROUP BY 1 ORDER BY 1""").fetchall()])

    grava(f"supl_tempo{sufixo}.csv", ["N", "threads", "segundos_tabelas"],
          [[len(ids), a.threads, f"{seg:.3f}"]])
    print(f"{len(ids)} samples, {len(grupos)} groups, down-sampling k={k}, {seg:.1f} s -> {a.saida}/supl_*.csv")


if __name__ == "__main__":
    main()
