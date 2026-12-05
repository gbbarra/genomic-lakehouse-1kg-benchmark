"""English version of the four data files cited in the article.

Reads the files copied unchanged from the campaign (dados_suplementares/, Portuguese column names) and
writes them to suplementar/ with English column names. Values are not changed, except the Portuguese
words listed in VALORES. The scripts of the article keep reading the original files.

Usage:  python -I codigo/traduzir_arquivos.py      (run from paper_lakehouse/)
"""
import csv
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
ORIGEM = RAIZ / "dados_suplementares"
DESTINO = RAIZ / "suplementar"

ARQUIVOS = {
    "lab_q1_fila_revisao.csv": ("pathogenic_alleles_above_1pct.csv", {
        "gene": "gene", "chrom": "chrom", "pos": "pos", "ref": "ref", "alt": "alt",
        "classificacao": "clinvar_classification", "estrelas": "clinvar_review_stars",
        "grupo": "superpopulation", "ac_grupo": "ac_superpopulation", "an_grupo": "an_superpopulation",
        "af_grupo": "af_superpopulation", "faf95_grupo": "faf95_superpopulation", "af_coorte": "af_cohort",
        "af_exac": "af_exac", "razao_local_sobre_exac": "ratio_superpopulation_to_exac",
        "homozigotos_observados": "homozygotes_observed", "homozigotos_esperados_hwe": "homozygotes_expected_hwe",
        "obs_sobre_esperado": "observed_over_expected", "regra_atingida": "frequency_criterion_met",
        "hgvs": "hgvs", "doenca": "clinvar_condition"}),
    "lab_q2_vus.csv": ("vus_above_1pct.csv", {
        "gene": "gene", "chrom": "chrom", "pos": "pos", "ref": "ref", "alt": "alt",
        "estrelas": "clinvar_review_stars", "grupo": "superpopulation", "ac_grupo": "ac_superpopulation",
        "af_grupo": "af_superpopulation", "faf95_grupo": "faf95_superpopulation", "af_coorte": "af_cohort",
        "faf95_coorte": "faf95_cohort", "regra_atingida": "frequency_criterion_met",
        "so_aparece_por_grupo": "above_1pct_only_by_superpopulation", "hgvs": "hgvs"}),
    "pos_p4_regioes_indel_suspeitas.csv": ("indel_unreliable_intervals.csv", {
        "intervalo": "interval", "n_indels": "n_indels", "n_indels_em_homopolimero": "n_indels_in_homopolymer",
        "pct_em_homopolimero": "pct_in_homopolymer", "n_indels_frequentes": "n_frequent_indels",
        "homopol_max": "longest_homopolymer"}),
    "varredura_threads.csv": ("thread_sweep.csv", {
        "campanha": "campaign", "ferramenta": "tool", "k": "threads_or_processes", "rep": "repetition",
        "tempo_s": "time_s", "detalhe": "detail"}),
}
# Portuguese values, by English column
VALORES = {
    "above_1pct_only_by_superpopulation": {"sim": "yes", "nao": "no"},
    "tool": {"conversao": "conversion"},
    "detail": {"soma das medianas Q4+Q5+Q7, N=1000": "sum of the medians of Q4, Q5, and Q7 at N = 1000",
               "soma das medianas Q4+Q5 x 2 formatos, N=500": "sum of the medians of Q4 and Q5 in the two formats at N = 500"},
}

DESTINO.mkdir(exist_ok=True)
for origem, (destino, colunas) in ARQUIVOS.items():
    with open(ORIGEM / origem, newline="", encoding="utf-8") as f:
        leitor = csv.DictReader(f)
        assert list(leitor.fieldnames) == list(colunas), (origem, leitor.fieldnames)
        linhas = list(leitor)
    with open(DESTINO / destino, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(colunas.values())
        for r in linhas:
            w.writerow([VALORES.get(en, {}).get(r[pt], r[pt]) for pt, en in colunas.items()])
    # nothing in Portuguese may be left in the translated columns
    for en, mapa in VALORES.items():
        if en in colunas.values():
            pt = next(k for k, v in colunas.items() if v == en)
            resto = {r[pt] for r in linhas} & set(mapa)
            assert resto <= set(mapa), resto
    print(f"{origem} -> {destino}: {len(linhas)} rows, {len(colunas)} columns")
