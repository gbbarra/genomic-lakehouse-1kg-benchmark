"""Quatro perguntas de rotina de um laboratório clínico, respondidas no lakehouse e cronometradas.

Dados: os Parquet da coorte (do próprio estudo) e o ClinVar GRCh38 baixado do NCBI
(scripts/clinvar_para_parquet.py). Nada de outro projeto.

  Q1  Para cada variante P/LP do ClinVar que os nossos pacientes carregam, qual a frequência NA
      POPULAÇÃO ATENDIDA, e quanto ela difere da frequência global que estava disponível quando a
      variante foi classificada (AF_EXAC, do próprio arquivo do ClinVar, independente da nossa
      coorte — ao contrário de AF_TGP). Saída: FILA DE REVISÃO, não reclassificação.
  Q2  Quantos VUS do ClinVar que os nossos pacientes carregam são frequentes demais em algum grupo
      para seguirem incertos (BA1 a 5%, BS1 a 1%), e quantos desses SÓ aparecem quando se olha por
      grupo em vez da coorte inteira.
  Q3  Quantos alelos P/LP cada paciente carrega, por grupo, e quantos em homozigose entre adultos
      presumidamente saudáveis.
  Q4  Que fração das variantes P/LP do ClinVar cai dentro do alvo de captura do laboratório.

LIMITES DECLARADOS, que o resultado repete:
  - O 1000 Genomes é painel de referência de adultos presumidamente saudáveis, não coorte clínica:
    serve para Q1 e Q2, mas os números de Q3 não são os de um laboratório de verdade.
  - Frequência alta NÃO implica benigno. Variante fundadora de doença recessiva é comum numa
    população e segue patogênica; a HbC, a 1,5% em AFR na nossa coorte, é o contraexemplo e sai
    marcada na própria lista. Sem modo de herança e doença não se decide, e por isso a saída é
    uma fila para o curador, não um rebaixamento.
  - Autossomos apenas (no chrX o número de cromossomos por amostra não é 2n).
  - Registros de chamador dedicado do DRAGEN e o alelo `*` ficam de fora (ver sql_copias).

Uso (dentro de codigo/, env strobe3):
    python scripts/perguntas_laboratorio.py [--n N] [--threads 16]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from scripts.analises_posicionais import sql_copias  # noqa: E402
from scripts.faf import faf95, teste_faf  # noqa: E402

CLINVAR = Path.home() / "strobe_v3" / "dados_clinvar" / "clinvar.parquet"
# Só as três classificações P/LP limpas. Ficam de fora, de propósito, cerca de 130 registros com
# 2+ estrelas das classes `low_penetrance`, `drug_response`, `risk_allele` e `association`: são
# exatamente as que se espera encontrar em frequência alta, e entrariam na fila de revisão como
# falso positivo garantido.
PLP = "classificacao IN ('Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic')"
VUS = "classificacao = 'Uncertain_significance'"
BA1, BS1 = 0.05, 0.01


def main() -> None:
    import duckdb

    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=0)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--memoria", default="12GB")
    ap.add_argument("--parquet", type=Path, default=RAIZ / "parquet_full")
    ap.add_argument("--clinvar", type=Path, default=CLINVAR)
    ap.add_argument("--bed", type=Path, default=RAIZ.parent / "dados" / "meta" / "Chamada-IDT_Exome_v2-p50.bed")
    ap.add_argument("--pop", type=Path, default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "populations.tsv")
    ap.add_argument("--amostras", type=Path,
                    default=RAIZ.parent / "dados_v3" / "1kg_3202_benchmark" / "samples_3202.txt")
    ap.add_argument("--saida", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--tmp", type=Path, default=RAIZ / "tmp_duckdb")
    a = ap.parse_args()
    teste_faf()

    ids = [s.strip() for s in a.amostras.read_text().splitlines() if s.strip()]
    if a.n:
        ids = ids[: a.n]
    pq = [str(a.parquet / f"{s}.parquet") for s in ids]
    pop = {r["sample_id"]: r for r in csv.DictReader(open(a.pop, encoding="utf-8"), delimiter="\t")}
    sp_de = {s: pop[s]["superpopulation"] for s in ids}
    grupos = sorted(set(sp_de.values()))
    n_sp = {g: sum(1 for s in ids if sp_de[s] == g) for g in grupos}
    an = {g: 2 * n_sp[g] for g in grupos}
    an_total = sum(an.values())

    a.tmp.mkdir(parents=True, exist_ok=True)
    a.saida.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute(f"SET threads = {a.threads}")
    con.execute(f"SET memory_limit = '{a.memoria}'")
    con.execute(f"SET temp_directory = '{a.tmp}'")
    con.execute("CREATE TABLE amostra_sp(amostra VARCHAR, sp VARCHAR)")
    con.executemany("INSERT INTO amostra_sp VALUES (?, ?)", [(s, sp_de[s]) for s in ids])
    tempos: dict[str, float] = {}

    def cronometrar(nome, sql):
        t = time.perf_counter()
        con.execute(sql)
        tempos[nome] = time.perf_counter() - t
        print(f"  [{tempos[nome]:7.2f} s] {nome}")

    print("montando as tabelas da coorte:")
    cronometrar("tabela: portadores por alelo e amostra (autossomos)", f"""
        CREATE TABLE alelo_amostra AS
        SELECT CHROM AS chrom, POS AS pos, REF AS ref, alelo AS alt,
               regexp_extract(filename, '/([^/]+)[.]parquet$', 1) AS amostra,
               MAX(copias) AS copias
        FROM ({sql_copias(pq)})
        WHERE CHROM NOT IN ('chrX', 'chrY', 'chrM')
        GROUP BY 1, 2, 3, 4, 5""")
    cols = ", ".join(
        f"COALESCE(COUNT(*) FILTER (WHERE s.sp = '{g}'), 0) AS port_{g}, "
        f"COALESCE(SUM(x.copias) FILTER (WHERE s.sp = '{g}'), 0) AS ac_{g}, "
        f"COALESCE(COUNT(*) FILTER (WHERE s.sp = '{g}' AND x.copias = 2), 0) AS hom_{g}"
        for g in grupos)
    cronometrar("tabela: contagem alélica por grupo", f"""
        CREATE TABLE av AS SELECT x.chrom, x.pos, x.ref, x.alt, {cols}
        FROM alelo_amostra x JOIN amostra_sp s ON x.amostra = s.amostra
        GROUP BY 1, 2, 3, 4""")
    for g in grupos:
        pior = con.execute(f"SELECT chrom, pos, ac_{g} FROM av WHERE ac_{g} > {an[g]} LIMIT 1").fetchone()
        assert pior is None, f"AC acima do AN em {g}: {pior}"
    print("  trava: nenhum alelo com AC acima do AN do grupo")

    cv = f"read_parquet('{a.clinvar}')"
    cronometrar("Q1/Q2: juntar coorte com ClinVar", f"""
        CREATE TABLE anot AS
        SELECT v.*, c.classificacao, c.estrelas, c.gene_info, c.hgvs, c.af_exac, c.af_esp, c.doenca
        FROM av v JOIN {cv} c USING (chrom, pos, ref, alt)""")

    def esc(x, d=6):
        return "" if x is None else f"{x:.{d}f}"

    def grava(nome, cab, linhas):
        with open(a.saida / nome, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(cab)
            w.writerows(linhas)

    # ---------- Q1: fila de revisão
    linhas = con.execute(f"""SELECT chrom, pos, ref, alt, classificacao, estrelas, gene_info, hgvs,
        af_exac, af_esp, doenca, {", ".join(f"ac_{g}, hom_{g}" for g in grupos)}
        FROM anot WHERE {PLP} AND estrelas >= 2""").fetchall()
    q1, var_grupo = [], []
    for r in linhas:
        chrom, pos, ref, alt, cls, est, gene, hgvs, exac, esp, doenca = r[:11]
        acs = {g: r[11 + 2 * i] for i, g in enumerate(grupos)}
        homs = {g: r[12 + 2 * i] for i, g in enumerate(grupos)}
        afs = {g: acs[g] / an[g] for g in grupos}
        gmax = max(afs, key=afs.get)
        if afs[gmax] == 0:
            continue
        faf = faf95(int(acs[gmax]), an[gmax])
        af_coorte = sum(acs.values()) / an_total
        # quanto o grupo de maior frequência difere do RESTO da coorte. A razão entre o maior e o
        # menor grupo não serve: quase todo alelo P/LP aparece num grupo só, o que dava 1,0.
        ac_resto = sum(acs.values()) - acs[gmax]
        an_resto = an_total - an[gmax]
        af_resto = ac_resto / an_resto if an_resto else 0.0
        n_grupos = sum(1 for v in afs.values() if v > 0)
        var_grupo.append({"razao": (afs[gmax] / af_resto) if af_resto > 0 else float("inf"),
                          "tem_exac": exac is not None, "n_grupos": n_grupos,
                          "af_grupo": afs[gmax], "af_resto": af_resto, "gene": (gene or "").split(":")[0],
                          "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "grupo": gmax,
                          "ac": int(acs[gmax]), "hom": int(homs[gmax]), "exac": exac,
                          "classificacao": cls, "estrelas": est})
        if faf > BS1:
            gene_curto = (gene or "").split(":")[0]
            # Homozigotos esperados por Hardy-Weinberg no grupo. Excesso entre adultos
            # presumidamente saudáveis é evidência a favor de benigno; FALTA grande é sinal de
            # problema de genotipagem (ou de seleção), e nos dois casos o curador precisa saber.
            n_amostras = an[gmax] // 2
            hom_esp = afs[gmax] ** 2 * n_amostras
            q1.append([gene_curto, chrom, pos, ref, alt, cls, est, gmax, int(acs[gmax]), an[gmax],
                       esc(afs[gmax]), esc(faf), esc(af_coorte), esc(exac) if exac is not None else "",
                       esc(afs[gmax] / exac, 1) if exac else "", int(homs[gmax]), f"{hom_esp:.1f}",
                       f"{homs[gmax] / hom_esp:.2f}" if hom_esp >= 1 else "",
                       "BA1" if faf > BA1 else "BS1", (hgvs or "")[:60], (doenca or "")[:70]])
    q1.sort(key=lambda x: -float(x[11]))
    grava("lab_q1_fila_revisao.csv",
          ["gene", "chrom", "pos", "ref", "alt", "classificacao", "estrelas", "grupo", "ac_grupo",
           "an_grupo", "af_grupo", "faf95_grupo", "af_coorte", "af_exac", "razao_local_sobre_exac",
           "homozigotos_observados", "homozigotos_esperados_hwe", "obs_sobre_esperado",
           "regra_atingida", "hgvs", "doenca"], q1)

    # ---------- Q2: VUS
    linhas = con.execute(f"""SELECT chrom, pos, ref, alt, estrelas, gene_info, hgvs,
        {", ".join(f"ac_{g}" for g in grupos)} FROM anot WHERE {VUS} AND estrelas >= 1""").fetchall()
    q2, so_por_grupo = [], 0
    for r in linhas:
        chrom, pos, ref, alt, est, gene, hgvs = r[:7]
        acs = {g: r[7 + i] for i, g in enumerate(grupos)}
        afs = {g: acs[g] / an[g] for g in grupos}
        gmax = max(afs, key=afs.get)
        if afs[gmax] == 0:
            continue
        faf = faf95(int(acs[gmax]), an[gmax])
        af_coorte = sum(acs.values()) / an_total
        if faf > BS1:
            regra = "BA1" if faf > BA1 else "BS1"
            # a coorte inteira já bastaria? se não, o achado depende de olhar por grupo
            faf_coorte = faf95(sum(acs.values()), an_total)
            dep_grupo = faf_coorte <= (BA1 if regra == "BA1" else BS1)
            so_por_grupo += dep_grupo
            q2.append([(gene or "").split(":")[0], chrom, pos, ref, alt, est, gmax, int(acs[gmax]),
                       esc(afs[gmax]), esc(faf), esc(af_coorte), esc(faf_coorte), regra,
                       "sim" if dep_grupo else "nao", (hgvs or "")[:60]])
    q2.sort(key=lambda x: -float(x[9]))
    grava("lab_q2_vus.csv",
          ["gene", "chrom", "pos", "ref", "alt", "estrelas", "grupo", "ac_grupo", "af_grupo",
           "faf95_grupo", "af_coorte", "faf95_coorte", "regra_atingida", "so_aparece_por_grupo",
           "hgvs"], q2)

    # ---------- Q3: carga por amostra
    t = time.perf_counter()
    carga = con.execute(f"""
        SELECT s.sp, COUNT(DISTINCT s.amostra) AS amostras,
               COUNT(*) AS alelos_plp, COUNT(*) FILTER (WHERE x.copias = 2) AS em_homozigose
        FROM alelo_amostra x JOIN amostra_sp s ON x.amostra = s.amostra
        JOIN {cv} c ON c.chrom = x.chrom AND c.pos = x.pos AND c.ref = x.ref AND c.alt = x.alt
        WHERE {PLP.replace('classificacao', 'c.classificacao')} AND c.estrelas >= 2
        GROUP BY 1 ORDER BY 1""").fetchall()
    tempos["Q3: carga P/LP por amostra"] = time.perf_counter() - t
    print(f"  [{tempos['Q3: carga P/LP por amostra']:7.2f} s] Q3: carga P/LP por amostra")
    grava("lab_q3_carga.csv",
          ["sp", "amostras", "alelos_plp_total", "por_amostra", "em_homozigose", "hom_por_1000_amostras"],
          [[sp, n, tot, f"{tot / n:.2f}", hom, f"{1000 * hom / n:.1f}"] for sp, n, tot, hom in carga])

    # ---------- Q4: cobertura do alvo
    t = time.perf_counter()
    cob = con.execute(f"""
        WITH b AS (SELECT * FROM read_csv('{a.bed}', delim='\t', header=false,
                   columns={{'chrom':'VARCHAR','ini':'BIGINT','fim':'BIGINT'}}))
        SELECT COUNT(*) AS total,
               COUNT(*) FILTER (WHERE EXISTS (SELECT 1 FROM b WHERE b.chrom = c.chrom
                                AND c.pos > b.ini AND c.pos <= b.fim)) AS dentro
        FROM {cv} c WHERE {PLP.replace('classificacao', 'c.classificacao')} AND c.estrelas >= 2
          AND c.chrom NOT IN ('chrX','chrY','chrM')""").fetchone()
    tempos["Q4: cobertura do alvo"] = time.perf_counter() - t
    print(f"  [{tempos['Q4: cobertura do alvo']:7.2f} s] Q4: cobertura do alvo")

    grava("lab_plp_alelos.csv",
          ["gene", "chrom", "pos", "ref", "alt", "classificacao", "estrelas", "grupo_de_maior_af",
           "ac_grupo", "af_grupo", "af_resto_da_coorte", "razao_grupo_sobre_resto", "n_grupos_com_o_alelo",
           "homozigotos_no_grupo", "af_exac"],
          [[v["gene"], v["chrom"], v["pos"], v["ref"], v["alt"], v["classificacao"], v["estrelas"],
            v["grupo"], v["ac"], esc(v["af_grupo"]), esc(v["af_resto"]),
            "inf" if v["razao"] == float("inf") else f"{v['razao']:.1f}", v["n_grupos"], v["hom"],
            esc(v["exac"]) if v["exac"] is not None else ""] for v in var_grupo])
    sem_exac = sum(1 for v in var_grupo if not v["tem_exac"])
    privados = sum(1 for v in var_grupo if v["n_grupos"] == 1)
    enriq10 = sum(1 for v in var_grupo if v["razao"] > 10)
    grava("lab_resumo.csv", ["metrica", "valor"], [
        ["alelos_plp_2estrelas_carregados", len(var_grupo)],
        ["plp_presentes_em_um_unico_grupo", privados],
        ["pct_presentes_em_um_unico_grupo", f"{100 * privados / len(var_grupo):.1f}" if var_grupo else ""],
        ["plp_com_af_de_grupo_acima_de_10x_o_resto", enriq10],
        ["pct_acima_de_10x_o_resto", f"{100 * enriq10 / len(var_grupo):.1f}" if var_grupo else ""],
        ["plp_sem_frequencia_global_no_clinvar", sem_exac],
        ["pct_sem_frequencia_global", f"{100 * sem_exac / len(var_grupo):.1f}" if var_grupo else ""],
        ["q1_fila_revisao", len(q1)],
        ["q2_vus_acima_do_limiar", len(q2)],
        ["q2_vus_que_so_aparecem_por_grupo", so_por_grupo],
        ["q4_plp_total_autossomos", cob[0]], ["q4_plp_dentro_do_alvo", cob[1]],
        ["q4_pct_dentro_do_alvo", f"{100 * cob[1] / cob[0]:.1f}"],
        ["segundos_total", f"{sum(tempos.values()):.1f}"]])
    grava("lab_tempos.csv", ["consulta", "segundos"], [[k, f"{v:.2f}"] for k, v in tempos.items()])

    print(f"\nQ1 fila de revisão: {len(q1)} variantes P/LP (2+ estrelas) acima de BS1 em algum grupo")
    print(f"Q2 VUS: {len(q2)} acima do limiar; {so_por_grupo} só aparecem olhando por grupo")
    print(f"Q4 cobertura: {cob[1]:,}/{cob[0]:,} ({100 * cob[1] / cob[0]:.1f}%) das P/LP dentro do alvo")
    print(f"tempo somado das consultas: {sum(tempos.values()):.1f} s")


if __name__ == "__main__":
    main()
