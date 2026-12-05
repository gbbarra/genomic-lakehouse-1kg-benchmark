"""Supplementary analyses that need only coordinates, the study's own reference and our genotypes.

NOTHING outside the study is read: the per-sample Parquet of the campaign, the reference FASTA the
campaign itself used, the capture-target BED and the five-gene panel BED, and populations.tsv.
No ClinVar, no gnomAD, no gene model, no annotation from any other project.

What a bare coordinate plus the reference sequence around it can settle:

  P1  which frequency criterion flags an allele: cohort AF, highest-group AF, or highest-group
      FAF95 (item B9, without needing to know which alleles are pathogenic)
  P2  alleles rare in the cohort as a whole but frequent in one superpopulation, with an
      enrichment ratio against the rest of the cohort (item B7, reframed as a positional question)
  P3  indels by homopolymer and short-tandem-repeat length, against SNVs in the same context as a
      control, with carrier depth (item A5)
  P4  capture-target intervals where indel calls look unreliable (the region list item A5 asks for)
  P5  indels whose length is not a multiple of 3 and that are frequent in one group, each with its
      repeat context, so a technical candidate can be told from a possible real one (item A6)
  P6  deletion/insertion ratio inside and outside repeats (item A3, without gene or constraint)

Allele unit, carrier rule and minimal representation are the campaign's. Allele counts are true
counts (a homozygote contributes 2); AN is 2n on autosomes and 2*females + males on chrX.
Writes resultados/pos_*.csv.

Usage (inside codigo/, env strobe3):
    python scripts/analises_posicionais.py [--n N] [--threads 16]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from scripts.faf import faf95, teste_faf  # noqa: E402
from scripts.queries import _lista  # noqa: E402
from scripts.referencia import Fasta, homopolimero, repeticao, teste_homopolimero  # noqa: E402
from scripts.v3_util import sql_alelo_minimo  # noqa: E402

NAO_REF = r"regexp_matches(GT, '(^|[/|])[1-9]')"
LIMIAR_COMUM = 0.01      # "frequent in a group"
RAZAO_MINIMA = 5.0          # group AF at least this many times the AF in the rest of the cohort
HOMOPOL_SUSPEITO = 6     # run length from which indel calls are usually considered unreliable


def sql_copias(parquets: list[str]) -> str:
    """One row per (record, carried allele) with how many copies THAT RECORD's genotype has.

    The copy count is computed inside the record, with list_filter over the genotype's own allele
    indices. An earlier version counted with COUNT(*) grouped by (position, file), which silently
    ADDED the copies of two records at the same position in the same sample — and DRAGEN does emit
    a second record there for the four loci it has a dedicated caller for (cyp2d6, gba, cyp21a2,
    hba), which produced allele frequencies above 100%.

    Records from those dedicated callers are dropped: the standard caller already covers the same
    positions, and their genotypes do not share the same semantics. The spanning-deletion
    placeholder `*` is not a variant allele and is dropped too.
    """
    return sql_alelo_minimo(
        "SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename, "
        "len(list_filter(alelos, x -> x = idx)) AS copias, dp FROM ("
        "SELECT CHROM, POS, REF, ALT, filename, dp, alelos, unnest(list_distinct(alelos)) AS idx FROM ("
        "SELECT CHROM, POS, REF, ALT, filename, FMT_DP AS dp, "
        "list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), "
        "x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1) AS alelos "
        f"FROM read_parquet({_lista(parquets)}, filename=true) "
        f"WHERE {NAO_REF} AND INFO_TargetedCaller IS NULL)) "
        "WHERE idx <= len(string_split(ALT, ',')) AND string_split(ALT, ',')[idx] <> '*'",
        ["filename", "copias", "dp"])


def main() -> None:
    import duckdb

    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=0)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--memoria", default="12GB")
    ap.add_argument("--parquet", type=Path, default=RAIZ / "parquet_full")
    ap.add_argument("--ref", type=Path, default=RAIZ.parent / "dados" / "ref" / "hg38_alt_masked_graph_v2.fa")
    ap.add_argument("--bed", type=Path, default=RAIZ.parent / "dados" / "meta" / "Chamada-IDT_Exome_v2-p50.bed")
    ap.add_argument("--painel", type=Path, default=RAIZ.parent / "dados" / "meta" / "panel_cancer.bed")
    ap.add_argument("--pop", type=Path, default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "populations.tsv")
    ap.add_argument("--amostras", type=Path,
                    default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "samples_3202.txt")
    ap.add_argument("--saida", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--tmp", type=Path, default=RAIZ / "tmp_duckdb")
    a = ap.parse_args()
    teste_faf()
    teste_homopolimero()

    ids = [s.strip() for s in a.amostras.read_text().splitlines() if s.strip()]
    if a.n:
        ids = ids[: a.n]
    pq = [str(a.parquet / f"{s}.parquet") for s in ids]
    pop = {r["sample_id"]: r for r in csv.DictReader(open(a.pop, encoding="utf-8"), delimiter="\t")}
    sp_de = {s: pop[s]["superpopulation"] for s in ids}
    grupos = sorted(set(sp_de.values()))
    n_sp = {g: sum(1 for s in ids if sp_de[s] == g) for g in grupos}
    n_f = {g: sum(1 for s in ids if sp_de[s] == g and pop[s]["sex"] == "F") for g in grupos}

    def an_de(g: str, chrom: str) -> int:
        return 2 * n_f[g] + (n_sp[g] - n_f[g]) if chrom == "chrX" else 2 * n_sp[g]

    a.tmp.mkdir(parents=True, exist_ok=True)
    a.saida.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute(f"SET threads = {a.threads}")
    con.execute(f"SET memory_limit = '{a.memoria}'")
    con.execute(f"SET temp_directory = '{a.tmp}'")
    con.execute("CREATE TABLE amostra_sp(amostra VARCHAR, sp VARCHAR)")
    con.executemany("INSERT INTO amostra_sp VALUES (?, ?)", [(s, sp_de[s]) for s in ids])

    t0 = time.perf_counter()
    con.execute(f"""
        CREATE TABLE alelo_grupo AS
        SELECT x.CHROM AS chrom, x.POS AS pos, x.REF AS ref, x.alelo AS alt, s.sp,
               SUM(x.copias) AS ac, COUNT(*) AS portadores, AVG(x.dp) AS dp_medio
        FROM (SELECT CHROM, POS, REF, alelo,
                     regexp_extract(filename, '/([^/]+)[.]parquet$', 1) AS amostra,
                     MAX(copias) AS copias, MAX(dp) AS dp
              FROM ({sql_copias(pq)}) GROUP BY 1, 2, 3, 4, 5) x
        JOIN amostra_sp s ON x.amostra = s.amostra
        GROUP BY 1, 2, 3, 4, 5""")
    # one row per allele, groups pivoted, so the Python side stays small
    cols_ac = ", ".join(f"COALESCE(SUM(ac) FILTER (WHERE sp = '{g}'), 0) AS ac_{g}" for g in grupos)
    cols_dp = ", ".join(f"AVG(dp_medio) FILTER (WHERE sp = '{g}') AS dp_{g}" for g in grupos)
    con.execute(f"""CREATE TABLE alelo AS
        SELECT chrom, pos, ref, alt, {cols_ac}, SUM(ac) AS ac_total,
               SUM(portadores) AS portadores, AVG(dp_medio) AS dp_medio, {cols_dp}
        FROM alelo_grupo GROUP BY 1, 2, 3, 4""")
    n_alelos = con.execute("SELECT COUNT(*) FROM alelo").fetchone()[0]
    seg_tab = time.perf_counter() - t0

    # ---- reference context for every allele (this is the "extrapolate from nearby positions" part)
    fa = Fasta(a.ref)
    ctx_csv = a.tmp / "contexto.csv"
    conferidos = divergentes = 0
    with open(ctx_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["chrom", "pos", "ref", "alt", "homopol", "rep_unidade", "rep_copias"])
        cur = con.execute("SELECT chrom, pos, ref, alt FROM alelo ORDER BY chrom, pos")
        while True:
            lote = cur.fetchmany(50000)
            if not lote:
                break
            for chrom, pos, ref, alt in lote:
                # self-test: the REF allele must match the reference at this coordinate
                if conferidos < 20000:
                    conferidos += 1
                    if fa.fetch(chrom, pos - 1, pos - 1 + len(ref)) != ref.upper():
                        divergentes += 1
                seq = fa.fetch(chrom, pos, pos + 60)   # sequence AFTER the anchor base
                u, c_ = repeticao(seq)
                w.writerow([chrom, pos, ref, alt, homopolimero(seq), u, c_])
    assert conferidos and divergentes == 0, f"REF não bate com a referência em {divergentes}/{conferidos}"
    print(f"referência conferida: {conferidos:,} alelos com REF idêntico ao FASTA, 0 divergências")

    con.execute(f"""CREATE TABLE contexto AS SELECT * FROM read_csv('{ctx_csv}', header=true,
        columns={{'chrom':'VARCHAR','pos':'BIGINT','ref':'VARCHAR','alt':'VARCHAR',
                 'homopol':'INTEGER','rep_unidade':'INTEGER','rep_copias':'INTEGER'}})""")
    con.execute("""CREATE TABLE av AS
        SELECT a.*, c.homopol, c.rep_unidade, c.rep_copias,
               len(a.alt) - len(a.ref) AS tam,
               CASE WHEN len(a.ref) = 1 AND len(a.alt) = 1 THEN 'SNV'
                    WHEN len(a.alt) > len(a.ref) THEN 'insercao'
                    WHEN len(a.ref) > len(a.alt) THEN 'delecao' ELSE 'MNV' END AS classe
        FROM alelo a JOIN contexto c USING (chrom, pos, ref, alt)""")

    # Frequency work is done on autosomes only. On chrX the number of chromosomes per sample is
    # not 2n: males are haploid outside the pseudoautosomal regions and diploid inside them. Those
    # regions were derived from our own data (scripts' sibling derivar_par.py: male calls are
    # diploid up to about chrX:2.8 Mb and again from about chrX:155.7 Mb), which agrees with the
    # standard PAR boundaries — but rather than carry that special case, chrX, chrY and chrM are
    # left out and said to be left out.
    con.execute("DELETE FROM av WHERE chrom IN ('chrX', 'chrY', 'chrM')")
    # guard: no group may carry more copies of an allele than it has chromosomes. This is what
    # catches a copy count that merged two records of the same sample (see sql_copias).
    for g in grupos:
        pior = con.execute(f"""SELECT chrom, pos, ref, alt, ac_{g} FROM av
            WHERE ac_{g} > {an_de(g, 'auto')} ORDER BY ac_{g} DESC LIMIT 1""").fetchone()
        assert pior is None, f"AC acima do AN em {g}: {pior}"
    n_auto = con.execute("SELECT COUNT(*) FROM av").fetchone()[0]
    print(f"trava: nenhum alelo com AC acima do AN; {n_auto:,} alelos em autossomos")

    an_tot = {c: sum(an_de(g, c) for g in grupos) for c in ("auto", "chrX")}

    def an_c(chrom): return an_tot["chrX"] if chrom == "chrX" else an_tot["auto"]

    # ---- P1 / P2: frequency criteria and group-differentiated alleles
    # FAF95 <= AF always, so only alleles already above the threshold by AF can cross it by FAF95
    cand = con.execute(f"""
        SELECT chrom, pos, ref, alt, classe, tam, homopol, rep_unidade, rep_copias, ac_total,
               {", ".join(f"ac_{g}" for g in grupos)}
        FROM av WHERE GREATEST({", ".join(f"ac_{g}" for g in grupos)}) > 0""").fetchall()
    criterio = {k: [0, 0] for k in ("af_coorte", "af_grupo_maior", "faf95_grupo_maior")}
    dif, frameshift = [], []
    for r in cand:
        chrom, pos, ref, alt, classe, tam, hp, ru, rc, act = r[:10]
        acs = dict(zip(grupos, r[10:]))
        af_c = act / an_c(chrom)
        afs = {g: acs[g] / an_de(g, chrom) for g in grupos}
        g_max = max(afs, key=afs.get)
        af_max = afs[g_max]
        faf = faf95(int(acs[g_max]), an_de(g_max, chrom)) if af_max > LIMIAR_COMUM else 0.0
        for nome, val in (("af_coorte", af_c), ("af_grupo_maior", af_max), ("faf95_grupo_maior", faf)):
            criterio[nome][0] += val > 0.01
            criterio[nome][1] += val > 0.05
        # differentiation is measured against the REST of the cohort, never against a ceiling on the
        # cohort AF: a group that is a fifth of the cohort cannot exceed 5x the ceiling by
        # construction, so such a cut would throw away exactly the most differentiated alleles
        if faf > LIMIAR_COMUM:
            ac_resto = act - acs[g_max]
            an_resto = an_c(chrom) - an_de(g_max, chrom)
            af_resto = ac_resto / an_resto if an_resto else 0.0
            razao = af_max / af_resto if af_resto > 0 else float("inf")
            if razao >= RAZAO_MINIMA:
                dif.append([chrom, pos, ref, alt, classe, tam, hp, ru, rc, g_max, int(acs[g_max]),
                            an_de(g_max, chrom), f"{af_max:.6f}", f"{faf:.6f}", f"{af_c:.6f}",
                            f"{af_resto:.6f}", "inf" if af_resto == 0 else f"{razao:.1f}",
                            "sim" if af_resto == 0 else "nao"])
        if classe in ("insercao", "delecao") and abs(tam) % 3 != 0 and af_max > LIMIAR_COMUM:
            frameshift.append([chrom, pos, ref, alt, classe, tam, hp, ru, rc, g_max,
                               f"{af_max:.6f}", f"{faf:.6f}", f"{af_c:.6f}"])
    dif.sort(key=lambda x: -float(x[13]))
    frameshift.sort(key=lambda x: -float(x[11]))

    def grava(nome, cab, linhas):
        with open(a.saida / nome, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(cab)
            w.writerows(linhas)

    grava("pos_p1_criterios.csv", ["criterio", "acima_de_1pct", "acima_de_5pct", "n_alelos"],
          [[k, v[0], v[1], len(cand)] for k, v in criterio.items()])
    cab_dif = ["chrom", "pos", "ref", "alt", "classe", "tam_pb", "homopol", "rep_unidade", "rep_copias",
               "grupo", "ac_grupo", "an_grupo", "af_grupo", "faf95_grupo", "af_coorte",
               "af_resto_da_coorte", "razao_enriquecimento", "privado_do_grupo"]
    grava("pos_p2_diferenciados.csv", cab_dif, dif)
    grava("pos_p5_frameshift_frequentes.csv",
          ["chrom", "pos", "ref", "alt", "classe", "tam_pb", "homopol", "rep_unidade", "rep_copias",
           "grupo", "af_grupo", "faf95_grupo", "af_coorte"], frameshift)

    # ---- P3: indels and SNVs by repeat context
    grava("pos_p3_contexto.csv",
          ["faixa_homopolimero", "classe", "n_alelos", "af_coorte_mediana", "dp_mediano",
           "pct_com_af_grupo_acima_1pct"],
          con.execute(f"""
            SELECT CASE WHEN homopol >= 10 THEN '10+' ELSE CAST(homopol AS VARCHAR) END AS faixa,
                   classe, COUNT(*),
                   median(ac_total / {an_tot['auto']}.0), median(dp_medio),
                   100.0 * AVG(CASE WHEN GREATEST({", ".join(f"ac_{g}" for g in grupos)}) > 0 AND
                        GREATEST({", ".join(f"ac_{g} * 1.0 / {2 * n_sp[g]}" for g in grupos)}) > 0.01
                        THEN 1 ELSE 0 END)
            FROM av WHERE chrom NOT IN ('chrX','chrY','chrM') AND classe IN ('SNV','insercao','delecao')
            GROUP BY 1, 2 ORDER BY CAST(replace(faixa,'+','') AS INTEGER), 2""").fetchall())

    # ---- P4: capture-target intervals where indel calls look unreliable
    con.execute(f"""CREATE TABLE bed AS SELECT chrom, ini, fim,
        chrom || ':' || ini || '-' || fim AS intervalo FROM read_csv('{a.bed}', delim='\t',
        header=false, columns={{'chrom':'VARCHAR','ini':'BIGINT','fim':'BIGINT'}})""")
    grava("pos_p4_regioes_indel_suspeitas.csv",
          ["intervalo", "n_indels", "n_indels_em_homopolimero", "pct_em_homopolimero",
           "n_indels_frequentes", "homopol_max"],
          con.execute(f"""
            SELECT b.intervalo, COUNT(*) AS n,
                   COUNT(*) FILTER (WHERE v.homopol >= {HOMOPOL_SUSPEITO}) AS nh,
                   round(100.0 * COUNT(*) FILTER (WHERE v.homopol >= {HOMOPOL_SUSPEITO}) / COUNT(*), 1),
                   COUNT(*) FILTER (WHERE GREATEST({", ".join(f"v.ac_{g} * 1.0 / {2 * n_sp[g]}" for g in grupos)}) > 0.01),
                   MAX(v.homopol)
            FROM av v JOIN bed b ON v.chrom = b.chrom AND v.pos > b.ini AND v.pos <= b.fim
            WHERE v.classe IN ('insercao','delecao')
            GROUP BY 1 HAVING nh >= 3 AND
                     COUNT(*) FILTER (WHERE GREATEST({", ".join(f"v.ac_{g} * 1.0 / {2 * n_sp[g]}" for g in grupos)}) > 0.01) >= 1
            ORDER BY nh DESC, n DESC""").fetchall())

    # ---- P6: deletion/insertion ratio inside and outside repeats
    grava("pos_p6_del_ins.csv", ["contexto", "delecoes", "insercoes", "razao_del_ins"],
          con.execute("""
            SELECT CASE WHEN homopol >= 6 THEN 'homopolímero >= 6'
                        WHEN rep_unidade BETWEEN 2 AND 6 AND rep_copias >= 3 THEN 'repetição curta >= 3 cópias'
                        ELSE 'sem repetição' END AS ctx,
                   COUNT(*) FILTER (WHERE classe = 'delecao'),
                   COUNT(*) FILTER (WHERE classe = 'insercao'),
                   round(COUNT(*) FILTER (WHERE classe = 'delecao') * 1.0 /
                         NULLIF(COUNT(*) FILTER (WHERE classe = 'insercao'), 0), 3)
            FROM av WHERE classe IN ('insercao','delecao') GROUP BY 1 ORDER BY 1""").fetchall())

    grava("pos_tempo.csv", ["N", "threads", "n_alelos", "segundos_tabelas"],
          [[len(ids), a.threads, n_alelos, f"{seg_tab:.1f}"]])
    print(f"\n{len(ids):,} amostras, {n_alelos:,} alelos distintos, tabelas em {seg_tab:.0f} s")
    print(f"P1 critérios: {criterio}")
    print(f"P2 diferenciados: {len(dif)}   P5 frameshift frequentes: {len(frameshift)}")
    print(f"saída em {a.saida}/pos_*.csv")


if __name__ == "__main__":
    main()
