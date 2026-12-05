"""Per-sample quality-control metrics for local reference limits (manuscript section 3.6).

One row per sample, computed in DuckDB over the per-sample Parquet files, with the same
genotype rules as the benchmark queries (scripts/queries.py):

  n_variantes    calls carrying a non-reference allele (rule of Q6)
  het_hom_auto   autosomal heterozygous / homozygous-alternative calls
  titv           transitions / transversions among biallelic SNVs with a non-reference call
  idr_baf        interdecile range of the ref/alt heterozygous allele fraction, depth >= 10 (Q10)
  x_het_hom      chrX heterozygous / homozygous-or-hemizygous ratio (Q9)

Writes resultados/qc_por_amostra.csv (sample, population, superpopulation, sex, metrics) and
resultados/qc_por_amostra_tempo.csv (wall time of the whole computation).

Do NOT run while a timed campaign phase is running: it loads the disk and the processor.

Usage (inside codigo/, env strobe3):
    python scripts/qc_por_amostra.py [--n N] [--threads 16] [--parquet DIR] [--pop FILE] [--saida DIR]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from scripts.queries import _ALELOS, _HET, _HOM, _amostra, _lista, sql_q9, sql_q10  # noqa: E402

AUTOSSOMOS = "CHROM NOT IN ('chrX', 'chrY', 'chrM')"
NAO_REF = r"regexp_matches(GT, '(^|[/|])[1-9]')"
SNV = "len(REF) = 1 AND regexp_matches(ALT, '^[ACGT]$')"
TRANSICAO = "(REF || ALT) IN ('AG', 'GA', 'CT', 'TC')"


def sql_metricas(parquets: list[str]) -> str:
    """Q6 count, autosomal het/hom and Ti/Tv per sample, in one pass over the files."""
    return (
        f"SELECT {_amostra()} AS amostra, "
        f"COUNT(*) FILTER (WHERE {NAO_REF}) AS n_variantes, "
        f"CAST(COUNT(*) FILTER (WHERE {AUTOSSOMOS} AND {_HET}) AS DOUBLE) / "
        f"NULLIF(COUNT(*) FILTER (WHERE {AUTOSSOMOS} AND {_HOM} AND len({_ALELOS}) = 2), 0) AS het_hom_auto, "
        f"CAST(COUNT(*) FILTER (WHERE {NAO_REF} AND {SNV} AND {TRANSICAO}) AS DOUBLE) / "
        f"NULLIF(COUNT(*) FILTER (WHERE {NAO_REF} AND {SNV} AND NOT ({TRANSICAO})), 0) AS titv "
        f"FROM read_parquet({_lista(parquets)}, filename=true) GROUP BY 1"
    )


def main() -> None:
    import duckdb

    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=0, help="first N samples of the stratified order (0 = all)")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--parquet", type=Path, default=RAIZ / "parquet_full")
    ap.add_argument("--pop", type=Path, default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "populations.tsv")
    ap.add_argument("--amostras", type=Path,
                    default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "samples_3202.txt")
    ap.add_argument("--saida", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--frio", action="store_true", help="evict the Parquet files from the page cache first")
    a = ap.parse_args()

    if a.amostras.exists():
        ids = [s.strip() for s in a.amostras.read_text().splitlines() if s.strip()]
    else:
        ids = sorted(p.stem for p in a.parquet.glob("*.parquet"))
    if a.n:
        ids = ids[: a.n]
    pq = [str(a.parquet / f"{s}.parquet") for s in ids]
    faltam = [p for p in pq if not Path(p).exists()]
    assert not faltam, f"{len(faltam)} Parquet files missing, e.g. {faltam[:3]}"

    pop = {r["sample_id"]: r for r in csv.DictReader(open(a.pop, encoding="utf-8"), delimiter="\t")}

    if a.frio:
        # same cold start as the benchmark: drop the Parquet pages from the page cache
        import os
        for p_ in pq:
            fd = os.open(p_, os.O_RDONLY)
            try:
                os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
            finally:
                os.close(fd)

    con = duckdb.connect()
    con.execute(f"SET threads = {a.threads}")
    t0 = time.perf_counter()
    m = {r[0]: r[1:] for r in con.execute(sql_metricas(pq)).fetchall()}
    idr = dict(con.execute(sql_q10(pq)).fetchall())
    x = dict(con.execute(sql_q9(pq)).fetchall())
    seg = time.perf_counter() - t0

    a.saida.mkdir(parents=True, exist_ok=True)
    sufixo = f"_N{a.n}" if a.n else ""
    with open(a.saida / f"qc_por_amostra{sufixo}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["amostra", "population", "superpopulation", "sex",
                    "n_variantes", "het_hom_auto", "titv", "idr_baf", "x_het_hom"])
        for s in ids:
            n_var, hh, tt = m[s]
            p = pop.get(s, {})
            w.writerow([s, p.get("population", ""), p.get("superpopulation", ""), p.get("sex", ""),
                        n_var, f"{hh:.6f}" if hh is not None else "", f"{tt:.6f}" if tt is not None else "",
                        f"{idr[s]:.6f}" if idr.get(s) is not None else "",
                        f"{x[s]:.6f}" if x.get(s) is not None else ""])
    with open(a.saida / f"qc_por_amostra_tempo{sufixo}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["N", "threads", "cache", "segundos"])
        w.writerow([len(ids), a.threads, "frio" if a.frio else "sem_controle", f"{seg:.3f}"])
    print(f"{len(ids)} samples, {seg:.1f} s -> {a.saida}/qc_por_amostra{sufixo}.csv")


if __name__ == "__main__":
    main()
