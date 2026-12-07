import math
"""Checks that each number quoted in the manuscript matches figures/valores.json.

Each check: (text that must appear in the manuscript, value recomputed from the JSON).
The text is built from the JSON with the same rounding used in the manuscript, so a mismatch
means the manuscript and the data disagree.

Usage:  python -I codigo/conferir_numeros.py      (run from paper_lakehouse/)
"""
import json
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
V = json.loads((RAIZ / "figures" / "valores.json").read_text(encoding="utf-8"))
T = (RAIZ / "artigo_lakehouse_imrd.md").read_text(encoding="utf-8")
L = V["latencia"]
R = V["registro_execucao"]


def f(x, d=2):
    return f"{x:,.{d}f}"


def t(q, b, n="3202"):
    return L[q][b]["t"][n]


checks = []
c = checks.append
# cohort
co = V["coorte"]
c(f"AFR {co['superpop']['AFR']}, AMR {co['superpop']['AMR']}, EAS {co['superpop']['EAS']}, "
  f"EUR {co['superpop']['EUR']}, SAS {co['superpop']['SAS']}")
c(f"{co['populacoes']} populations")
c(f"{co['sexo_M']:,} samples are registered as male and {co['sexo_F']:,} as female")
c(f"{R['sitios_joint']:,} sites")
comp = V["composicao_subcoortes"]
c100 = comp["100"]
c(f"AFR {c100['AFR']}, AMR {c100['AMR']}, EAS {c100['EAS']}, EUR {c100['EUR']}, and SAS {c100['SAS']} at 100 samples")
# coverage
cob = V["cobertura"]
c(f"All {cob['celulas_duckdb']} DuckDB cells")
_rod = {1: "first round", 2: "first two rounds", 3: "three rounds"}[cob['reps_por_celula']]
c(f"all {cob['celulas_bcftools']} bcftools cells of the {_rod}")
assert cob["repeticoes_invalidas"] == 0
# size
g = V["tamanho_GB"]["3202"]
for k in ("parquet_full_bytes", "vcfgz_persample_bytes", "joint_bcf_bytes", "joint_vcfgz_bytes"):
    c(f"{g[k]:.2f} GB")
r = V["tamanho_razoes_N3202"]
c(f"{r['persample_vcfgz_sobre_parquet55']:.2f} times smaller than the per-sample")
c(f"{r['parquet55_sobre_joint_bcf']:.2f} times larger than the joint BCF")
c(f"{r['parquet55_sobre_joint_vcfgz']:.2f} times larger than the joint VCF.gz")
ti = V["tamanho_indices_N3202"]
assert 0 < max(ti["joint_vcfgz_MB"], ti["joint_bcf_MB"]) < 1
c(f"added {ti['persample_vcfgz_GB']:.2f} GB to the per-sample VCF.gz files and less than 1 MB to each joint file")
c(f"{R['hemizigotos_por_amostra']} per sample on average")
# positional
for q in ("Q1_brca1", "Q2_panel"):
    for b in ("duckdb", "vcfgz", "bcf"):
        c(f"{t(q, b):.2f}")
c(f"from {L['Q1_brca1']['speedup_vcfgz']['100']:.2f} at 100 samples to {L['Q1_brca1']['speedup_vcfgz']['3202']:.2f} at 3,202")
c(f"k = {L['Q1_brca1']['duckdb']['k']:.2f}")
c(f"k = {L['Q1_brca1']['vcfgz']['k']:.2f} for VCF.gz")
c(f"Q11, which restricts the population join to the five-gene panel, took {t('Q11_pop_freq', 'duckdb'):.2f}, "
  f"{t('Q11_pop_freq', 'vcfgz'):.2f}, and {t('Q11_pop_freq', 'bcf'):.2f} s")
# scans
s = V["speedup_8_varredura_N3202"]
c(f"{round(s['vcfgz_min']):,} to {round(s['vcfgz_max']):,} times faster than bcftools on VCF.gz")
c(f"{round(s['bcf_min']):,} to {round(s['bcf_max']):,} times faster than bcftools on BCF")
c(f"{t('Q6_per_sample', 'duckdb'):.2f} s with DuckDB against {round(t('Q6_per_sample', 'vcfgz')):,} s "
  f"({round(t('Q6_per_sample', 'vcfgz') / 60)} min) with VCF.gz and {round(t('Q6_per_sample', 'bcf')):,} s")
c(f"{t('Q7_pop_join', 'duckdb'):.2f} s with DuckDB against {round(t('Q7_pop_join', 'vcfgz')):,} s "
  f"({round(t('Q7_pop_join', 'vcfgz') / 60)} min) with VCF.gz and {round(t('Q7_pop_join', 'bcf')):,} s")
c(f"from {round(L['Q3_hom_alt']['speedup_vcfgz']['100'])} at 100 samples to {round(L['Q3_hom_alt']['speedup_vcfgz']['3202'])} at 3,202")
_8 = [q for q in L if q not in ("Q1_brca1", "Q2_panel", "Q11_pop_freq")]
assert len(_8) == 8
_scan, _qcq = ("Q3_hom_alt", "Q4_carriers", "Q5_singletons"), ("Q8_high_vaf", "Q9_sex_check_x", "Q10_idr_baf")


def _faixa(qs, b, div=1, d=0):
    v = [t(q, b) / div for q in qs]
    lo, hi = f"{min(v):.{d}f}", f"{max(v):.{d}f}"
    return lo if lo == hi else f"{lo} to {hi}"


c(f"DuckDB took {_faixa(_scan, 'duckdb', d=1)} s in the three cohort scans, against {_faixa(_scan, 'vcfgz', 60)} min "
  f"with VCF.gz and {_faixa(_scan, 'bcf', 60)} min with BCF, and {_faixa(_qcq, 'duckdb', d=1)} s in the three "
  f"quality-control queries, against {_faixa(_qcq, 'vcfgz', 60)} min and {_faixa(_qcq, 'bcf', 60)} min")
_d8, _v8 = [t(q, "duckdb") for q in _8], [t(q, "vcfgz") / 60 for q in _8]
c(f"DuckDB took {min(_d8):.1f} to {max(_d8):.0f} s and bcftools on VCF.gz {min(_v8):.0f} to {max(_v8):.0f} min "
  f"({round(s['vcfgz_min']):,} to {round(s['vcfgz_max']):,} times longer)")  # abstract
assert [q for q in _8 if L[q]["bcf"]["k"] < L[q]["vcfgz"]["k"]] == ["Q10_idr_baf"]
c("similar or larger exponent in all but Q10")
e = V["expoentes"]
c(f"k from {e['duckdb']['min_11']:.2f} to {e['duckdb']['max_11']:.2f}; median {e['duckdb']['mediana_11']:.2f}")
c(f"k from {e['vcfgz']['min_8']:.2f} to {e['vcfgz']['max_8']:.2f} (median {e['vcfgz']['mediana_8_varredura']:.2f}) on VCF.gz")
c(f"from {e['bcf']['min_8']:.2f} to {e['bcf']['max_8']:.2f} (median {e['bcf']['mediana_8_varredura']:.2f}) on BCF")
c(f"R² of at least {int(min(e['vcfgz']['r2_min_8'], e['bcf']['r2_min_8'])*100)/100:.2f}")  # truncado: "at least" não pode arredondar para cima
bv = V["bcf_vs_vcfgz_8"]
c(f"BCF was up to {bv['max']:.2f} times faster")
assert round(bv["min"], 1) <= 1.0
su = V["suite_N3202"]
c(f"took {round(su['duckdb_s'])} s with DuckDB, {su['vcfgz_h']:.1f} h with VCF.gz, and {su['bcf_h']:.1f} h with BCF")
d = V["dispersao"]
c(f"median of {d['duckdb_cv_mediana_pct']:.2f}% (maximum {d['duckdb_cv_max_pct']:.2f}%)")
c(f"it exceeded 20% in {d['duckdb_cv_acima_20']} of the {d['duckdb_celulas']} cells")
# memory (from REGISTRO_EXECUCAO)
c(f"{R['q10_pico_memoria_vcfgz_GB']:.2f} GB on VCF.gz and {R['q10_pico_memoria_bcf_GB']:.2f} GB on BCF")
c(f"{R['max_alelos_alt']} alternative alleles, and only {R['sitios_mais_100_alelos']} of the {R['sitios_joint']:,} sites")
# agreement
er = V["equivalencia_resumo"]
c(f"all {er['comparacoes']} comparisons")
assert er["vcf_igual_bcf"] == er["comparacoes"]
c(f"identical answers in {er['exatas']} of {er['comparacoes']} comparisons")
c("including " + ", ".join(er["exatas_4_escalas"][:-1]) + f", and {er['exatas_4_escalas'][-1]} at every cohort size")
c(f"Q9 identified {V['q9_xy_N3202']:,} samples")
eq = V["equivalencia"]
dif = {q: [x["duckdb"] - x["vcfgz"] for x in eq[q].values()] for q in eq}
assert all(abs(v) == 1 for q in ("Q4_carriers", "Q7_pop_join") for v in dif[q])
assert dif["Q8_high_vaf"][:-1] == [0] * (len(dif["Q8_high_vaf"]) - 1) and abs(dif["Q8_high_vaf"][-1]) == 1
a5 = [abs(v) for v in dif["Q5_singletons"]]
c(f"Q5 differed by {min(a5)} to {max(a5)} alleles, at most {er['div_max_pct']:.3f}%")
assert er["div_max_query"] == "Q5_singletons"
# Q5 after Amendment 8 (bcftools command without the rejoining step) and its allele-by-allele diagnosis
assert all(v < 0 for v in dif["Q5_singletons"])            # "always with fewer singletons in DuckDB"
qc5, qd5 = V["q5_corrigida"], V["q5_diagnostico"]["3202"]
assert all(qc5[n]["vcfgz"]["depois_n"] == qc5[n]["bcf"]["depois_n"] == eq["Q5_singletons"][n]["vcfgz"] for n in qc5)
assert qd5["orig_duckdb_duas_linhas"] == qd5["orig_duckdb_duas_linhas_autossomos"] == qd5["corr_so_bcftools_estrela"]
assert qd5["corr_so_duckdb_estrela"] == qd5["corr_so_duckdb_distinct"] == qd5["corr_so_bcftools_distinct"] == 0
assert qd5["duckdb_count_distinct"] == qd5["bcftools_corrigido"] == eq["Q5_singletons"]["3202"]["vcfgz"]
assert -dif["Q5_singletons"][-1] == qd5["orig_duckdb_duas_linhas"]
c(f"this happened in {qd5['orig_duckdb_duas_linhas']} alleles")
c(f"gave {qd5['duckdb_count_distinct']:,} singletons, the bcftools answer")
_a5o = [qc5[n]["dif_antes"] for n in qc5]
assert min(_a5o) < 0 < max(_a5o)                           # "in either direction"
assert qd5["orig_representacao"] == 0
assert all(qd5[f"orig_bcftools_{k}_{g}"] == 0 for k in ("perdeu", "a_mais") for g in ("autossomos", "chrY"))
c(f"missed {min(a5)} to {max(a5)} singletons at each cohort size")
assert V["cache_quente"]["q5_comando_bcftools"] == "corrected"
# warm-cache control
cq = V["cache_quente"]
c(f"bcftools took {cq['bcftools_razao_min']:.2f} to {cq['bcftools_razao_max']:.2f} times its cold time (median {cq['bcftools_razao_mediana']:.2f})")
c(f"DuckDB was up to {cq['duckdb_ganho_max']:.2f} times faster (median {cq['duckdb_ganho_mediana']:.2f})")
c(f"was unchanged ({cq['duckdb_ganho_min']:.2f} times its cold time)")
assert min(cq["duckdb_frio_sobre_quente"], key=cq["duckdb_frio_sobre_quente"].get) == "Q7_pop_join"
_d, _b = cq["duckdb_s"], cq["bcftools_s"]
c(f"Q1 and Q2 took {_d['Q1_brca1']:.2f} and {_d['Q2_panel']:.2f} s, against {_b['Q1_brca1|vcfgz']:.2f} and {_b['Q2_panel|vcfgz']:.2f} s")
c(f"Q11 took {_d['Q11_pop_freq']:.2f} s, against {_b['Q11_pop_freq|vcfgz']:.2f} s")
c(f"remained {round(cq['varredura_razao_min'])} to {round(cq['varredura_razao_max']):,} times faster")
# ingestion
ig = V["ingestao"]
a = ig["ajustes"]
c(f"from zero to {ig['N_final']:,} samples in {ig['passos']} batches")
c(f"{ig['conv_media_s']:.1f} ± {ig['conv_dp_s']:.1f} s")
c(f"k = {a['conv']['k']:.2f}; R² = {a['conv']['r2']:.2f}".replace("-", "−"))
c(f"from {a['cascade']['primeiro_s']:.1f} s for the first batch to {a['cascade']['ultimo_s']:.1f} s for the last (k = {a['cascade']['k']:.2f}; R² = {a['cascade']['r2']:.2f})")
c(f"from {a['remerge']['primeiro_s']:.1f} s to {a['remerge']['ultimo_s']:.1f} s (k = {a['remerge']['k']:.2f}; R² = {a['remerge']['r2']:.2f})")
c(f"added {a['bcf']['primeiro_s']:.1f} s to {a['bcf']['ultimo_s']:.1f} s")
c(f"reached {ig['cruzamento_remerge_base']} samples")
c(f"reached {ig['cruzamento_cascade_base']} samples")
tm = ig["total_min"]
c(f"took {tm['conv']:.1f} min with Parquet conversion, {tm['cascade']:.1f} min ({ig['razao_cascade_conv']:.1f} times longer)")
c(f"and {tm['remerge']:.1f} min ({ig['razao_remerge_conv']:.1f} times longer)")
c(f"merging took {round(a['cascade']['ultimo_s'] / a['conv']['ultimo_s'])} times and rebuilding "
  f"{round(a['remerge']['ultimo_s'] / a['conv']['ultimo_s'])} times longer than conversion")
c(f"took {round(tm['conv'])} min with Parquet, against {round(tm['cascade'])} and {round(tm['remerge'])} min")  # abstract
import csv, statistics as st
dep = [float(x["parquet_deposito_s"]) for x in csv.DictReader(open(RAIZ / "dados_v3_previa" / "ingestao.csv", encoding="utf-8"))]
c(f"median of {st.median(dep):.2f} s (maximum {max(dep):.2f} s)")

# large batches (Amendment 6)
G = V["ingestao_grande"]
g2, g3 = G["2000"], G["3202"]
m2, m3 = g2["mediana_s"], g3["mediana_s"]
c(f"took {m2['conv']:.1f} s at 2,000 samples and {m3['conv']:.1f} s at 3,202")
c(f"took {m2['cascade']:,.0f} s and {m3['cascade']:,.0f} s ({g2['cascade_sobre_conv']:.0f} and {g3['cascade_sobre_conv']:.0f} times longer)")
c(f"took {m2['remerge']:,.0f} s and {m3['remerge']:,.0f} s ({g2['remerge_sobre_conv']:.0f} and {g3['remerge_sobre_conv']:.0f} times longer)")
c(f"added {m2['bcf']:,.0f} s and {m3['bcf']:,.0f} s")
_aj = max(g[k_] for g in (g2["amplitude_rel_pct"], g3["amplitude_rel_pct"]) for k_ in ("cascade", "remerge", "bcf"))
_ac = max(g2["amplitude_rel_pct"]["conv"], g3["amplitude_rel_pct"]["conv"])
c(f"at most {math.ceil(_aj)}% for the joint strategies and {math.ceil(_ac)}% for conversion")
c(f"took {round(m3['cascade'] / 60)} min, against {round(m3['conv'])} s with Parquet")
assert g2["metodo_remerge"] == g3["metodo_remerge"] == ["dois_niveis"]

# local QC limits (Amendment 9)
Q = V["qc_local"]; M = Q["metricas"]
c(f"took {Q['segundos_duckdb']:.1f} s to compute in one DuckDB query")
nv, hh = M["n_variantes"], M["het_hom_auto"]
_out = ["AMR", "EAS", "EUR", "SAS"]
c(f"from {nv['AFR']['inf']:,.0f} to {nv['AFR']['sup']:,.0f} in AFR samples and from "
  f"{min(nv[s]['inf'] for s in _out):,.0f} to {max(nv[s]['sup'] for s in _out):,.0f} in the other four")
c(f"from {hh['AFR']['inf']:.2f} to {hh['AFR']['sup']:.2f} in AFR and from "
  f"{min(hh[s]['inf'] for s in _out):.2f} to {max(hh[s]['sup'] for s in _out):.2f} in the others")
c(f"flagged {nv['fora_conjunto_por_sp']['AFR']} AFR and {nv['fora_conjunto_por_sp']['AMR']} AMR samples")
c(f"and {hh['fora_conjunto_por_sp']['AFR']} AFR and {hh['fora_conjunto_por_sp']['AMR']} AMR samples for the")
c(f"(pooled limits {M['titv']['todos']['inf']:.2f} to {M['titv']['todos']['sup']:.2f})")
c(f"({M['idr_baf']['todos']['inf']:.3f} to {M['idr_baf']['todos']['sup']:.3f})")

# ---------------------------------------------------------------- supplementary analyses (5 Dec 2026)
# Sources: dados_suplementares/*.csv, copied unchanged from the campaign's resultados/.
import collections as _col
import csv as _csv2
import statistics as _st

SUP = RAIZ / "dados_suplementares"


def _ler(nome):
    with open(SUP / nome, newline="", encoding="utf-8") as _f:
        return list(_csv2.DictReader(_f))


# v3 joint file
c(f"has {R['sitios_joint']:,} sites")
# ClinVar file
_meta = _ler("clinvar_meta.csv")[0]
assert _meta["file_date"] == "2026-11-29"
c(f"29 November 2026; {int(_meta['alelos_no_parquet']):,} alleles")
# 3.7: join, alleles, worklist
_res = {r["metrica"]: r["valor"] for r in _ler("lab_resumo.csv")}
_tp = {r["consulta"]: float(r["segundos"]) for r in _ler("lab_tempos.csv")}
_tab = sum(v for k, v in _tp.items() if k.startswith("tabela"))
_join = next(v for k, v in _tp.items() if k.startswith("Q1/Q2"))
c(f"({_tab:.0f} s to build), joining it to ClinVar took {_join:.1f} s")
_nplp = int(_res["alelos_plp_2estrelas_carregados"])
c(f"carried {_nplp:,} pathogenic or likely pathogenic alleles")
c(f"{int(_res['plp_presentes_em_um_unico_grupo']):,} ({_res['pct_presentes_em_um_unico_grupo']}%) were seen in a single superpopulation")
c(f"{int(_res['plp_sem_frequencia_global_no_clinvar']):,} ({_res['pct_sem_frequencia_global']}%) had no global")
assert 0.85 < int(_res["plp_presentes_em_um_unico_grupo"]) / _nplp < 0.95     # "nine in ten"
assert 0.35 < int(_res["plp_sem_frequencia_global_no_clinvar"]) / _nplp < 0.45  # "four in ten"
_q1 = _ler("lab_q1_fila_revisao.csv")
_rz = [float(r["razao_local_sobre_exac"]) for r in _q1 if r["razao_local_sobre_exac"]]
assert len(_q1) == 11 and len(_rz) == 8   # "Eleven", "the eight with one"
c(f"at {min(_rz):.1f} to {max(_rz):.1f} times the ExAC frequency in the eight with one")
_rot = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r["rotulo"] for r in _ler("lab_q1_rotulos.csv")}
_al = {_rot[(r["chrom"], r["pos"], r["ref"], r["alt"])]: r for r in _q1}


def _pct(rot):
    return f"{100 * float(_al[rot]['af_grupo']):.1f}% in {_al[rot]['grupo']}"


c(f"HBB p.Glu7Val (HbS; {_pct('HBB p.Glu7Val (HbS)')})")
c(f"GJB2 p.Val37Ile ({_pct('GJB2 p.Val37Ile')})")
c(f"p.Val142Ile ({_pct('TTR p.Val142Ile')})")
c(f"the CFTR 5T allele (c.1210-12T[5]; {_pct('CFTR c.1210-12T[5] (5T)')})")
c(f"HBB p.Glu7Lys (HbC; {_pct('HBB p.Glu7Lys (HbC)')})")
for _r in ("CYP21A2 p.Val282Leu", "GJB2 p.Met34Thr", "TTR p.Val142Ile", "BCHE p.Asp98Gly",
           "ABCA4 p.Arg2107His", "CD36 p.Thr111fs", "C6 p.Asp627fs"):
    c(f"{_r} ({_pct(_r)})")


def _hom(rot):
    return int(_al[rot]["homozigotos_observados"]), float(_al[rot]["homozigotos_esperados_hwe"])


c("HbS had {} homozygote against {:.1f} expected".format(*_hom("HBB p.Glu7Val (HbS)")))
c("GJB2 p.Val37Ile had {} against {:.1f} and the CFTR 5T allele {} against {:.1f}".format(
    *_hom("GJB2 p.Val37Ile"), *_hom("CFTR c.1210-12T[5] (5T)")))
_q2 = _ler("lab_q2_vus.csv")
_so = [r for r in _q2 if r["so_aparece_por_grupo"] == "sim"]
c(f"{len(_q2)} had an FAF95 above 1% in some superpopulation, and {len(_so)} of them reached their "
  f"threshold (1% for {sum(r['regra_atingida'] == 'BS1' for r in _so)}, "
  f"5% for {sum(r['regra_atingida'] == 'BA1' for r in _so)})")
c(f"the {len(_q2)} variants of uncertain significance")
# carriers and capture coverage
_carga = _ler("lab_q3_carga.csv")
_port = {r["sp"]: int(r["amostras"]) for r in _carga}
_n = V["coorte"]["superpop"]
_fr = {g: 100 * _port[g] / _n[g] for g in _port}
c(f"{sum(_port.values()):,} ({100 * sum(_port.values()) / sum(_n.values()):.1f}%) carried at least one")
_gmin, _gmax = min(_fr, key=_fr.get), max(_fr, key=_fr.get)
c(f"from {_fr[_gmin]:.1f}% ({_gmin}) to {_fr[_gmax]:.1f}% ({_gmax})")
c(f"Of the {int(_res['q4_plp_total_autossomos']):,} autosomal pathogenic")
c(f"{int(_res['q4_plp_dentro_do_alvo']):,} ({_res['q4_pct_dentro_do_alvo']}%) lay inside the capture target")
_pl = _ler("lab_plp_alelos.csv")
_firmes = [r for r in _pl if r["af_exac"] and float(r["af_exac"]) > 0 and int(r["ac_grupo"]) >= 5]
c(f"over the {len(_firmes)} alleles seen at least five times")
# allele totals
assert V["equivalencia"]["Q4_carriers"]["3202"]["duckdb"] == 2032639
c("counted 2,032,639 distinct alleles")
_p1 = {r["criterio"]: r for r in _ler("pos_p1_criterios.csv")}
_naut = int(_p1["af_coorte"]["n_alelos"])
c(f"{_naut:,} autosomal alleles remained")
c(f"Of the {_naut:,} autosomal alleles, {int(_p1['af_coorte']['acima_de_1pct']):,} exceeded 1% in the pooled "
  f"cohort, {int(_p1['af_grupo_maior']['acima_de_1pct']):,} in the superpopulation of highest frequency, and "
  f"{int(_p1['faf95_grupo_maior']['acima_de_1pct']):,} when")
# spectrum by superpopulation
_esp = _col.defaultdict(dict)
for _r in _ler("supl_espectro.csv"):
    _esp[_r["sp"]][_r["classe"]] = int(_r["n_alelos"])
_snv = [100 * e["SNV"] / sum(e.values()) for e in _esp.values()]
c(f"SNVs were {min(_snv):.1f}% to {max(_snv):.1f}% of the distinct alleles")
_tt = [int(r["transicoes"]) / int(r["transversoes"]) for r in _ler("supl_titv.csv")]
c(f"ratio was {min(_tt):.2f} to {max(_tt):.2f}")
_di = [e["delecao"] / e["insercao"] for e in _esp.values()]
c(f"outnumbered insertions {min(_di):.2f} to {max(_di):.2f} times")
_tam = _col.Counter()
for _r in _ler("supl_indel_tamanho.csv"):
    _tam[int(_r["tamanho_pb"])] += int(_r["n_alelos"])
_tt_ind = sum(_tam.values())
c(f"{100 * (_tam[1] + _tam[-1]) / _tt_ind:.1f}% changed one base and "
  f"{100 * sum(v for k, v in _tam.items() if abs(k) <= 3) / _tt_ind:.1f}% three bases or fewer")
c(f"a deletion of {-min(_tam)} bases and an insertion of {max(_tam)}")
_sg = {r["sp"]: 100 * int(r["n_singletons_sub"]) / int(r["n_alelos_sub"]) for r in _ler("supl_singletons.csv")}
_k = {r["n_amostras_sub"] for r in _ler("supl_singletons.csv")}
assert _k == {"490"}
_smin, _smax = min(_sg, key=_sg.get), max(_sg, key=_sg.get)
c(f"reduced to 490 samples, it ranged from {_sg[_smin]:.1f}% ({_smin}) to {_sg[_smax]:.1f}% ({_smax})")
# indels in repeats
_ctx = _col.defaultdict(dict)
for _r in _ler("pos_p3_contexto.csv"):
    _ctx[_r["faixa_homopolimero"]][_r["classe"]] = _r


def _ind_snv(faixa):
    d = _ctx[faixa]
    return (int(d["delecao"]["n_alelos"]) + int(d["insercao"]["n_alelos"])) / int(d["SNV"]["n_alelos"])


_r10, _r1 = _ind_snv("10+"), _ind_snv("1")
c(f"indels were {_r10 / _r1:.0f} times more frequent", )
c(f"({_r10:.2f} against {_r1:.3f} indels per SNV)")
c(f"{float(_ctx['10+']['delecao']['pct_com_af_grupo_acima_1pct']):.1f}% of the deletions exceeded 1% in some "
  f"superpopulation, against {float(_ctx['1']['delecao']['pct_com_af_grupo_acima_1pct']):.1f}% outside them")
c(f"fell from {float(_ctx['1']['delecao']['dp_mediano']):.0f} to {float(_ctx['10+']['delecao']['dp_mediano']):.0f}")
_p6 = {r["contexto"]: float(r["razao_del_ins"]) for r in _ler("pos_p6_del_ins.csv")}
_fora = next(v for k, v in _p6.items() if k.startswith("sem"))
_hp6 = next(v for k, v in _p6.items() if k.startswith("homopol"))
c(f"was {_fora:.2f} outside repeats and {_hp6:.2f} in homopolymers of six or more bases")
_nreg = len(_ler("pos_p4_regioes_indel_suspeitas.csv"))
c(f"{_nreg:,} of the 188,329 capture intervals")
c(f"the {_nreg:,} capture intervals listed as unreliable")

# Supplementary Data S4: thread sweep made before the measurements (campaign file varredura_threads.csv)
_vt = _ler("varredura_threads.csv")


def _tot(ferramenta):
    """Time by setting; merge and conversion ran twice and the campaign took the mean."""
    d = {}
    for _r in _vt:
        if _r["ferramenta"] == ferramenta:
            d.setdefault(int(_r["k"]), []).append(float(_r["tempo_s"]))
    return {k: sum(v) / len(v) for k, v in d.items()}


def _escolha(tempos, tol=0.05):
    """Rule of the campaign (escolher_threads): within 5% of the fastest, the smaller setting."""
    return min(k for k, x in tempos.items() if x <= min(tempos.values()) * (1 + tol))


_vd, _vb, _vm, _vc = _tot("duckdb"), _tot("bcftools"), _tot("merge"), _tot("conversao")
assert (_escolha(_vd), _escolha(_vb), _escolha(_vm), _escolha(_vc)) == (16, 2, 2, 16)
c(f"{_escolha(_vd)} threads for DuckDB ({_vd[16]:.1f} s against {_vd[1]:.1f} s with one thread "
  f"for Q4, Q5, and Q7 at 1,000 samples)")
c(f"{_escolha(_vb)} threads for bcftools")
c(f"(4 to 16 threads within {math.ceil(100 * max(_vb[k] / _vb[2] - 1 for k in (4, 8, 16)))}% of 2)")
c(f"{_escolha(_vm)} threads for the merge used in ingestion, and {_escolha(_vc)} processes for Parquet conversion")
c("`thread_sweep.csv`, with the thread sweep made before the measurements")

# Supplementary File S1: its text, run as printed on the 100-sample cohort (conferir_suplemento_consultas.py)
import re as _re
_s1 = (RAIZ / "suplementar" / "queries_check_N100.txt").read_text(encoding="utf-8").strip().splitlines()
assert not any("DIFFERENT" in x for x in _s1)
_m = _re.match(r"(\d+)/(\d+) answers equal", _s1[-1])
assert _m and _m.group(1) == _m.group(2), _s1[-1]
_n_cmd = sum(1 for x in _s1 if " same " in x and "first command" not in x)  # commands shown in queries.md
c(f"the {_n_cmd} statements and commands returned the answers recorded in the campaign")
assert (RAIZ / "suplementar" / "queries.md").exists()

# bcftools on joint files normalized beforehand (codigo/extra/medir_normalizado.py)
import csv as _csv
import sys as _sys
_sys.path.insert(0, str(RAIZ / "codigo" / "extra"))
from frases_normalizado import frases as _frases  # noqa: E402
for _n in ("1000", "3202"):
    _fz = _frases(_n)
    assert len(_fz["reps"]) == 16 and all(r == 3 for r in _fz["reps"].values()), ("reps", _n, _fz["reps"])
_fz = _frases("3202")
for _k in ("f1", "f2", "f3", "f4"):
    c(_fz[_k])
_camp = {}
for _arq in ("bcftools_raw.csv", "bcftools_raw_q5c2.csv"):
    for _r in _csv.DictReader(open(RAIZ / "dados_v3_previa" / _arq)):
        if _r["query"] == "Q5_singletons" and _arq == "bcftools_raw.csv":
            continue
        _camp[(_r["N"], _r["backend"], _r["query"])] = _r["result_count"]
for _r in _csv.DictReader(open(RAIZ / "dados_v3_previa" / "normalizado" / "tempo_normalizado.csv")):
    assert _r["rc"] == "0" and _r["resultado"] == _camp[(_r["N"], _r["backend"], _r["query"])], _r

# item-by-item concordance (codigo/extra/concordancia_conjuntos.py)
_cj = json.loads((RAIZ / "dados_v3_previa" / "concordancia_conjuntos" / "N3202_resumo.json").read_text(encoding="utf-8"))
for _q in ("Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q11_pop_freq"):
    assert _cj[_q]["so_duckdb"] == _cj[_q]["so_bcftools"] == 0, _q
for _q in ("Q4_carriers", "Q7_pop_join", "Q8_high_vaf"):
    assert _cj[_q]["so_bcftools"] == 0 and _cj[_q]["so_duckdb"] == 1, _q
    assert _cj[_q]["ex_so_duckdb"][0].startswith("chr22	42128936	"), _q
_c5 = _cj["Q5_singletons"]
assert _c5["so_duckdb"] == 0 and _c5["ambos"] == _c5["duckdb"]
c(f"the {_c5['duckdb']:,} singletons of DuckDB were all among the {_c5['bcftools']:,} of bcftools")
_c6 = _cj["Q6_per_sample"]
assert _c6["diferentes"] == 0 and _c6["iguais"] == 3202 == _c6["em_comum"]
c(f"(Q6; {_c6['total_bcftools']:,} in total)")
assert _cj["Q9_sex_check_x"]["valor_diferente"] == 0 and _cj["Q9_sex_check_x"]["em_comum"] == 3202
_c10 = _cj["Q10_idr_baf"]
assert _c10["diferentes_a_0_001"] == 0 and _c10["em_comum"] == 3202
c(f"largest difference {round(_c10['dif_abs_max'] * 1e7):d} × 10⁻⁷")

falhas = [x for x in checks if x not in T]
print(f"{len(checks) - len(falhas)}/{len(checks)} checks found in the manuscript")
for x in falhas:
    print("  MISSING:", x)
