"""Numbers and figures for the lakehouse benchmark manuscript (STROBE v2 campaign).

Reads only the result files of campaign 20260805_1906 (latency, size, equivalence) and
20260807_1407 (incremental ingestion), copied unchanged from
D:/strobe_v2_linux_20261016/resultados/ into ../dados/.

Writes:
    figures/valores.json            every number quoted in the manuscript
    figures/Figure_1_Study_Design.png
    figures/Figure_2_Disk_Size.png
    figures/Figure_3_Latency_Scaling.png
    figures/Figure_4_Speedup_Exponent.png
    figures/Figure_5_Equivalence.png
    figures/Figure_6_Ingestion.png

Usage:  python -I codigo/figuras_artigo.py            (run from paper_lakehouse/)
"""
import csv
import json
import math
import os
import statistics as st
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RAIZ = Path(__file__).resolve().parent.parent
# Defaults reproduce the v2 manuscript. The v3 preview sets FIG_DADOS, FIG_SAIDA, FIG_CAMPANHA,
# FIG_ESCALAS and FIG_REPS_BCF (bcftools repetitions used; later ones are ignored).
DADOS = Path(os.environ.get("FIG_DADOS", RAIZ / "dados"))
FIG = Path(os.environ.get("FIG_SAIDA", RAIZ / "figures"))
FIG.mkdir(exist_ok=True)

CAMPANHA = os.environ.get("FIG_CAMPANHA", "20260805_1906")
ESCALAS = [int(x) for x in os.environ.get("FIG_ESCALAS", "100,500,1000,3202").split(",")]
REPS_BCF = int(os.environ.get("FIG_REPS_BCF", "3"))
MARCA = os.environ.get("FIG_MARCA", "")
# ingestion may come from another folder while the v3 ingestion run is pending
DADOS_ING = Path(os.environ.get("FIG_DADOS_INGESTAO", DADOS))
QUERIES = ["Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons", "Q6_per_sample",
           "Q7_pop_join", "Q8_high_vaf", "Q9_sex_check_x", "Q10_idr_baf", "Q11_pop_freq"]
CURTO = {q: q.split("_")[0] for q in QUERIES}
TITULO = {
    "Q1_brca1": "Q1 BRCA1 region", "Q2_panel": "Q2 five-gene panel",
    "Q3_hom_alt": "Q3 homozygous alleles", "Q4_carriers": "Q4 alleles with a carrier",
    "Q5_singletons": "Q5 singleton alleles", "Q6_per_sample": "Q6 variants per sample",
    "Q7_pop_join": "Q7 alleles by superpopulation", "Q8_high_vaf": "Q8 allele fraction > 0.9",
    "Q9_sex_check_x": "Q9 chrX sex check", "Q10_idr_baf": "Q10 BAF interdecile range",
    "Q11_pop_freq": "Q11 panel by superpop."}
FAMILIA = {"Q1_brca1": "positional", "Q2_panel": "positional", "Q11_pop_freq": "positional + join",
           "Q3_hom_alt": "cohort scan", "Q4_carriers": "cohort scan", "Q5_singletons": "cohort scan",
           "Q6_per_sample": "per-sample", "Q7_pop_join": "join", "Q8_high_vaf": "QC",
           "Q9_sex_check_x": "QC", "Q10_idr_baf": "QC"}

# order used in every figure: by access pattern
ORDEM = ["Q1_brca1", "Q2_panel", "Q11_pop_freq", "Q3_hom_alt", "Q4_carriers", "Q5_singletons",
         "Q6_per_sample", "Q7_pop_join", "Q8_high_vaf", "Q9_sex_check_x", "Q10_idr_baf"]
GRUPOS = [("Positional", ["Q1_brca1", "Q2_panel", "Q11_pop_freq"]),
          ("Cohort scan", ["Q3_hom_alt", "Q4_carriers", "Q5_singletons"]),
          ("Per-sample", ["Q6_per_sample"]), ("Join", ["Q7_pop_join"]),
          ("Quality control", ["Q8_high_vaf", "Q9_sex_check_x", "Q10_idr_baf"])]
PERGUNTA = {
    "Q1_brca1": "Which alleles occur in BRCA1?",
    "Q2_panel": "Which alleles occur in a five-gene panel (BRCA1, BRCA2, TP53, ATM, CHEK2)?",
    "Q11_pop_freq": "Q7 restricted to the five-gene panel",
    "Q3_hom_alt": "Which alleles are homozygous in at least one sample?",
    "Q4_carriers": "How many distinct alleles have at least one carrier?",
    "Q5_singletons": "Which alleles occur in exactly one sample?",
    "Q6_per_sample": "How many variants does each sample carry?",
    "Q7_pop_join": "How are alleles distributed across superpopulations?",
    "Q8_high_vaf": "Which alleles have an allele fraction > 0.9 in some sample?",
    "Q9_sex_check_x": "Does the chrX het/hom ratio indicate one or two X chromosomes?",
    "Q10_idr_baf": "Interdecile range of the heterozygous allele fraction per sample"}

# Okabe-Ito palette, as in the other manuscripts of the group
COR = {"duckdb": "#0072B2", "vcfgz": "#D55E00", "bcf": "#E69F00", "persample": "#CC79A7",
       "v1": "#56B4E9", "verde": "#009E73", "cinza": "#6B6B6B", "linha": "#BBBBBB"}
ROTULO = {"duckdb": "Parquet + DuckDB", "vcfgz": "Joint VCF.gz + bcftools", "bcf": "Joint BCF + bcftools"}
DPI = 300
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight", "savefig.dpi": DPI})


REMEDIDAS = []   # cells replaced by their remeasurement (load on the host above one core)
# Amendment 8: bcftools Q5 without the rejoining step. "_q5c2" is the second attempt; the first
# ("_q5c", 5 Dec 2026, 00:12) failed in all 36 measurements (rc=255) and is kept only on the campaign machine.
Q5C_ARQ = "bcftools_raw_q5c2.csv"
_Q5C_CACHE = None


def q5c():
    """Corrected bcftools Q5 (Amendment 8) by (N, backend, rep); empty while not measured."""
    global _Q5C_CACHE
    if _Q5C_CACHE is None:
        _Q5C_CACHE = {}
        if (DADOS / Q5C_ARQ).exists():
            novas = {(r["N"], r["backend"], r["rep"]): r for r in _csv(DADOS / Q5C_ARQ)
                     if r["query"] == "Q5_singletons" and r["valida"] == "1"}
            esperado = {(str(n), b, str(k)) for n in ESCALAS for b in ("vcfgz", "bcf")
                        for k in range(1, REPS_BCF + 1)}
            assert esperado <= set(novas), ("corrected Q5 incomplete", sorted(esperado - set(novas)))
            _Q5C_CACHE = {k: novas[k] for k in esperado}
    return _Q5C_CACHE


def _csv(caminho):
    with open(caminho, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def ler(nome):
    """Reads a result file; cells remeasured after the campaign replace the original ones.

    The original files stay unchanged. Remeasurements: duckdb_rem_multi.csv (whole DuckDB cell,
    three repetitions), duckdb_rem_quente.csv (warm cache), and bcftools_raw_rem_multi_rK.csv
    (one bcftools repetition, which replaces original repetition K).
    """
    linhas = _csv(DADOS / nome)
    if nome in ("duckdb.csv", "duckdb_quente.csv"):
        rem = DADOS / ("duckdb_rem_multi.csv" if nome == "duckdb.csv" else "duckdb_rem_quente.csv")
        if rem.exists():
            novas = {(r["N"], r["query"]): r for r in _csv(rem)}
            for i, r in enumerate(linhas):
                k = (r["N"], r["query"])
                if k in novas:
                    assert novas[k]["result_count"] == r["result_count"], ("answer changed", nome, k)
                    REMEDIDAS.append({"arquivo": nome, "N": int(k[0]), "query": k[1], "rep": "3 reps",
                                      "antes_s": float(r["tempo_mediana_s"]),
                                      "depois_s": float(novas[k]["tempo_mediana_s"])})
                    linhas[i] = novas[k]
    if nome == "bcftools_raw.csv":
        for rep in ("1", "2", "3"):
            rem = DADOS / f"bcftools_raw_rem_multi_r{rep}.csv"
            if not rem.exists():
                continue
            for nr in _csv(rem):
                if nr["valida"] != "1":
                    continue
                k = (nr["N"], nr["query"], nr["backend"], rep)
                for i, r in enumerate(linhas):
                    if (r["N"], r["query"], r["backend"], r["rep"]) == k:
                        assert nr["result_count"] == r["result_count"], ("answer changed", k)
                        REMEDIDAS.append({"arquivo": nome, "N": int(k[0]), "query": k[1], "backend": k[2],
                                          "rep": rep, "antes_s": float(r["tempo_s"]),
                                          "depois_s": float(nr["tempo_s"])})
                        linhas[i] = dict(nr, rep=rep)
        # Amendment 8: the corrected Q5 replaces the original bcftools Q5 (times and answers)
        novas = q5c()
        for i, r in enumerate(linhas):
            k = (r["N"], r["backend"], r["rep"])
            if r["query"] == "Q5_singletons" and k in novas:
                linhas[i] = novas[k]
    if nome == "equivalencia.csv" and q5c():
        novas = q5c()
        for r in linhas:
            if r["query"] != "Q5_singletons":
                continue
            for b, col in (("vcfgz", "bcftools_vcfgz"), ("bcf", "bcftools_bcf")):
                cont = {novas[(r["N"], b, str(k))]["result_count"] for k in range(1, REPS_BCF + 1)}
                assert len(cont) == 1, ("corrected Q5 answer varies between repetitions", r["N"], b)
                r[col] = cont.pop()
            r["status"] = "ok" if r["duckdb_count"] == r["bcftools_vcfgz"] == r["bcftools_bcf"] else "diverge"
    return linhas


def ajuste_potencia(ns, ts):
    """OLS of log t on log N; returns exponent k, intercept and R^2."""
    x = np.log(np.asarray(ns, float))
    y = np.log(np.asarray(ts, float))
    k, a = np.polyfit(x, y, 1)
    pred = a + k * x
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return float(k), float(a), (1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")


V = {"fontes": {"latencia_tamanho_equivalencia": f"campaign {CAMPANHA} ({DADOS.name})",
                "ingestao": "campaign 20260807_1407", "dados": "dados/*.csv (copied from "
                "D:/strobe_v2_linux_20261016/resultados)"}}

# ---------------------------------------------------------------- latency
tempo = {}  # (backend, query, N) -> median seconds
cv_duck = []
for r in ler("duckdb.csv"):
    assert r["campanha"] == CAMPANHA
    tempo[("duckdb", r["query"], int(r["N"]))] = float(r["tempo_mediana_s"])
    assert int(r["reps"]) == 3
    cv_duck.append(float(r["cv_pct"]))

reps_bcf = defaultdict(list)
invalidas = 0
for r in ler("bcftools_raw.csv"):
    assert r["campanha"] == CAMPANHA
    if int(r["rep"]) > REPS_BCF:
        continue
    if r["valida"] != "1":
        invalidas += 1
        continue
    reps_bcf[(r["backend"], r["query"], int(r["N"]))].append(float(r["tempo_s"]))
amp_bcf = []
for chave, ts in reps_bcf.items():
    assert len(ts) == REPS_BCF, chave
    tempo[chave] = st.median(ts)
    amp_bcf.append({"chave": chave, "amp_rel_pct": 100 * (max(ts) - min(ts)) / st.median(ts),
                    "amp_abs_s": max(ts) - min(ts), "mediana": st.median(ts)})

n_duck = len([k for k in tempo if k[0] == "duckdb"])
n_bcf_reps = sum(len(v) for v in reps_bcf.values())
V["cobertura"] = {"celulas_duckdb": n_duck, "repeticoes_bcftools": n_bcf_reps,
                  "repeticoes_invalidas": invalidas, "reps_por_celula": REPS_BCF,
                  "celulas_bcftools": len(reps_bcf)}

lat = {}
for q in QUERIES:
    lat[q] = {}
    for b in ("duckdb", "vcfgz", "bcf"):
        ts = [tempo[(b, q, n)] for n in ESCALAS]
        k, a, r2 = ajuste_potencia(ESCALAS, ts)
        lat[q][b] = {"t": dict(zip(map(str, ESCALAS), ts)), "k": round(k, 2), "r2": round(r2, 3)}
    for n in ESCALAS:
        d = tempo[("duckdb", q, n)]
        lat[q].setdefault("speedup_vcfgz", {})[str(n)] = tempo[("vcfgz", q, n)] / d
        lat[q].setdefault("speedup_bcf", {})[str(n)] = tempo[("bcf", q, n)] / d
V["latencia"] = lat

soma = {b: sum(tempo[(b, q, 3202)] for q in QUERIES) for b in ("duckdb", "vcfgz", "bcf")}
V["suite_N3202"] = {"duckdb_s": soma["duckdb"], "vcfgz_s": soma["vcfgz"], "bcf_s": soma["bcf"],
                    "vcfgz_h": soma["vcfgz"] / 3600, "bcf_h": soma["bcf"] / 3600,
                    "razao_vcfgz": soma["vcfgz"] / soma["duckdb"], "razao_bcf": soma["bcf"] / soma["duckdb"]}

posicionais = ["Q1_brca1", "Q2_panel", "Q11_pop_freq"]
varredura = [q for q in QUERIES if q not in posicionais]
V["expoentes"] = {}
for b in ("duckdb", "vcfgz", "bcf"):
    V["expoentes"][b] = {"mediana_11": st.median([lat[q][b]["k"] for q in QUERIES]),
                         "mediana_8_varredura": st.median([lat[q][b]["k"] for q in varredura]),
                         "min_8": min(lat[q][b]["k"] for q in varredura),
                         "max_8": max(lat[q][b]["k"] for q in varredura),
                         "r2_min_8": min(lat[q][b]["r2"] for q in varredura)}
V["expoentes"]["duckdb"]["min_11"] = min(lat[q]["duckdb"]["k"] for q in QUERIES)
V["expoentes"]["duckdb"]["max_11"] = max(lat[q]["duckdb"]["k"] for q in QUERIES)
sp8 = [lat[q]["speedup_vcfgz"]["3202"] for q in varredura]
sp8b = [lat[q]["speedup_bcf"]["3202"] for q in varredura]
V["speedup_8_varredura_N3202"] = {"vcfgz_min": min(sp8), "vcfgz_max": max(sp8),
                                  "bcf_min": min(sp8b), "bcf_max": max(sp8b)}
V["bcf_vs_vcfgz_8"] = {"min": min(tempo[("vcfgz", q, 3202)] / tempo[("bcf", q, 3202)] for q in varredura),
                       "max": max(tempo[("vcfgz", q, 3202)] / tempo[("bcf", q, 3202)] for q in varredura)}
V["dispersao"] = {
    "duckdb_cv_mediana_pct": st.median(cv_duck), "duckdb_cv_max_pct": max(cv_duck),
    "bcf_amp_mediana_pct": st.median([x["amp_rel_pct"] for x in amp_bcf]),
    "bcf_amp_max_pct": max(x["amp_rel_pct"] for x in amp_bcf),
    "bcf_amp_mediana_pct_ge1s": st.median([x["amp_rel_pct"] for x in amp_bcf if x["mediana"] >= 1]),
    "bcf_amp_max_pct_ge1s": max(x["amp_rel_pct"] for x in amp_bcf if x["mediana"] >= 1),
    "bcf_amp_abs_max_ms_sub1s": 1000 * max(x["amp_abs_s"] for x in amp_bcf if x["mediana"] < 1),
    "duckdb_cv_acima_20": sum(1 for x in cv_duck if x > 20), "duckdb_celulas": len(cv_duck),
    "celulas_ge1s": sum(1 for x in amp_bcf if x["mediana"] >= 1),
    "celulas_sub1s": sum(1 for x in amp_bcf if x["mediana"] < 1)}

# ---------------------------------------------------------------- size
tam = {int(r["N"]): {k: int(v) / 1e9 for k, v in r.items() if k not in ("N", "campanha")}
       for r in ler("tamanho.csv") if r.get("campanha", CAMPANHA) == CAMPANHA}
t3 = tam[3202]
V["tamanho_GB"] = {str(n): {k: round(v, 3) for k, v in d.items()} for n, d in tam.items()}
V["tamanho_razoes_N3202"] = {
    "persample_vcfgz_sobre_parquet55": t3["vcfgz_persample_bytes"] / t3["parquet_full_bytes"],
    "persample_vcfgz_sobre_parquet12": (t3["vcfgz_persample_bytes"] / t3["parquet_v1_bytes"]
                                        if t3["parquet_v1_bytes"] else None),
    "parquet55_sobre_joint_vcfgz": t3["parquet_full_bytes"] / t3["joint_vcfgz_bytes"],
    "parquet55_sobre_joint_bcf": t3["parquet_full_bytes"] / t3["joint_bcf_bytes"],
    "joint_bcf_sobre_joint_vcfgz": t3["joint_bcf_bytes"] / t3["joint_vcfgz_bytes"],
    "parquet55_sobre_parquet12": (t3["parquet_full_bytes"] / t3["parquet_v1_bytes"]
                                  if t3["parquet_v1_bytes"] else None)}
# the sizes reported are those of the data files; the index files (.tbi, .csi) are given apart
V["tamanho_indices_N3202"] = {
    "persample_vcfgz_GB": t3["vcfgz_persample_com_indice_bytes"] - t3["vcfgz_persample_bytes"],
    "joint_vcfgz_MB": 1000 * (t3["joint_vcfgz_com_indice_bytes"] - t3["joint_vcfgz_bytes"]),
    "joint_bcf_MB": 1000 * (t3["joint_bcf_com_indice_bytes"] - t3["joint_bcf_bytes"])}

# ---------------------------------------------------------------- equivalence
eq = {}
for r in ler("equivalencia.csv"):
    if r.get("campanha", CAMPANHA) != CAMPANHA:
        continue
    d, v, b = int(r["duckdb_count"]), int(r["bcftools_vcfgz"]), int(r["bcftools_bcf"])
    eq.setdefault(r["query"], {})[r["N"]] = {"duckdb": d, "vcfgz": v, "bcf": b,
                                             "div_pct": 100 * abs(d - v) / v, "vcf_eq_bcf": v == b}
V["equivalencia"] = eq
V["equivalencia_resumo"] = {
    "comparacoes": sum(len(x) for x in eq.values()),
    "exatas": sum(1 for x in eq.values() for c in x.values() if c["duckdb"] == c["vcfgz"]),
    "vcf_igual_bcf": sum(1 for x in eq.values() for c in x.values() if c["vcf_eq_bcf"]),
    "exatas_4_escalas": [CURTO[q] for q in QUERIES if all(c["duckdb"] == c["vcfgz"] for c in eq[q].values())],
    "div_max_pct": max(c["div_pct"] for x in eq.values() for c in x.values()),
    "div_max_query": max(((c["div_pct"], q) for q, x in eq.items() for c in x.values()))[1]}

# ---------------------------------------------------------------- corrected Q5 (Amendment 8)
# Original bcftools Q5 (with the rejoining step), read from the unchanged campaign file.
Q5_ORIG = defaultdict(list)
for r in _csv(DADOS / "bcftools_raw.csv"):
    if r["query"] == "Q5_singletons" and r["valida"] == "1" and int(r["rep"]) <= REPS_BCF:
        Q5_ORIG[(int(r["N"]), r["backend"])].append(r)
if q5c():
    _q5 = {}
    for n in ESCALAS:
        _q5[str(n)] = {"duckdb_n": eq["Q5_singletons"][str(n)]["duckdb"]}
        for b in ("vcfgz", "bcf"):
            _ant = Q5_ORIG[(n, b)]
            _dep = [q5c()[(str(n), b, str(k))] for k in range(1, REPS_BCF + 1)]
            assert len(_ant) == REPS_BCF and len({r["result_count"] for r in _ant}) == 1
            _ta = st.median(float(r["tempo_s"]) for r in _ant)
            _td = st.median(float(r["tempo_s"]) for r in _dep)
            assert _td == tempo[(b, "Q5_singletons", n)]
            _q5[str(n)][b] = {"antes_s": _ta, "depois_s": _td, "antes_sobre_depois": _ta / _td,
                              "antes_n": int(_ant[0]["result_count"]), "depois_n": int(_dep[0]["result_count"]),
                              "pico_memoria_MB": max(int(r["maxrss_kb"]) for r in _dep) / 1024}
        _q5[str(n)]["dif_antes"] = _q5[str(n)]["duckdb_n"] - _q5[str(n)]["vcfgz"]["antes_n"]
        _q5[str(n)]["dif_depois"] = _q5[str(n)]["duckdb_n"] - _q5[str(n)]["vcfgz"]["depois_n"]
    V["q5_corrigida"] = _q5

# Breakdown of the Q5 difference: read-only diagnosis run on the campaign machine after the measurements
# (diag_q5_seguro.py), one summary per cohort size. It has to reproduce the answers that were measured.
_diag = {}
for n in ESCALAS:
    _arq = DADOS / f"q5_diagnostico_N{n}.csv"
    if not _arq.exists():
        continue
    _d = {r["metrica"]: int(r["valor"]) for r in _csv(_arq)}
    assert _d["duckdb_count_estrela"] == eq["Q5_singletons"][str(n)]["duckdb"], ("Q5 diagnosis, DuckDB", n)
    assert _d["bcftools_original"] == int(Q5_ORIG[(n, "vcfgz")][0]["result_count"]), ("Q5 diagnosis, original", n)
    if q5c():
        assert _d["bcftools_corrigido"] == int(q5c()[(str(n), "vcfgz", "1")]["result_count"]), \
            ("Q5 diagnosis, corrected", n)
    assert _d["orig_mudam"] == (_d["orig_duckdb_duas_linhas"] + _d["orig_bcftools_perdeu"]
                                + _d["orig_bcftools_a_mais"] + _d["orig_representacao"])
    assert _d["orig_mudam"] == _d["orig_so_duckdb"] + _d["orig_so_bcftools"]
    _diag[str(n)] = _d
if _diag:
    V["q5_diagnostico"] = _diag

# ---------------------------------------------------------------- populations
pop = {}
with open(DADOS / "populations.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        pop[r["sample_id"]] = r
V["coorte"] = {"n": len(pop),
               "superpop": {s: sum(1 for r in pop.values() if r["superpopulation"] == s)
                            for s in ("AFR", "AMR", "EAS", "EUR", "SAS")},
               "populacoes": len({r["population"] for r in pop.values()}),
               "sexo_M": sum(1 for r in pop.values() if r["sex"] == "M"),
               "sexo_F": sum(1 for r in pop.values() if r["sex"] == "F")}
comp = {}
for n in ESCALAS:
    comp[str(n)] = {}
    for s in ("AFR", "AMR", "EAS", "EUR", "SAS"):
        p = DADOS / "superpop" / f"{s}.N{n}.txt"
        comp[str(n)][s] = sum(1 for ln in p.read_text().splitlines() if ln.strip()) if p.exists() else 0
    assert sum(comp[str(n)].values()) == n, (n, comp[str(n)])
V["composicao_subcoortes"] = comp
V["q9_xy_N3202"] = eq["Q9_sex_check_x"]["3202"]["duckdb"]

# ---------------------------------------------------------------- ingestion
TEM_INGESTAO = (DADOS_ING / "ingestao.csv").exists()
if TEM_INGESTAO:
    with open(DADOS_ING / "ingestao.csv", newline="", encoding="utf-8") as _f:
        ing = list(csv.DictReader(_f))
    assert len({r["campanha"] for r in ing}) == 1
    base = [int(r["n_de"]) for r in ing]
    serie = {"conv": [float(r["parquet_conversao_s"]) for r in ing],
             "dep": [float(r["parquet_deposito_s"]) for r in ing],
             "cascade": [float(r["vcfgz_cascade_s"]) for r in ing],
             "remerge": [float(r["vcfgz_remerge_s"]) for r in ing],
             "bcf": [float(r["bcf_s"]) for r in ing]}
    npara = [int(r["n_para"]) for r in ing]
    ajuste_ing = {}
    for nome, ys in serie.items():
        k, a, r2 = ajuste_potencia(npara, ys)
        ajuste_ing[nome] = {"k": round(k, 2), "r2": round(r2, 2), "primeiro_s": ys[0], "ultimo_s": ys[-1]}


    def cruzamento(outra):
        """Cohort size after the first batch in which the joint strategy cost more than conversion."""
        for n_, c, o in zip(npara, serie["conv"], serie[outra]):
            if o > c:
                return n_
        return None


    V["ingestao"] = {"passos": len(ing), "lote": 25, "N_final": npara[-1], "alvo": 1000,
                     "ajustes": ajuste_ing,
                     "conv_media_s": st.mean(serie["conv"]), "conv_dp_s": st.stdev(serie["conv"]),
                     "cruzamento_remerge_base": cruzamento("remerge"),
                     "cruzamento_cascade_base": cruzamento("cascade"),
                     "total_min": {k: sum(v) / 60 for k, v in serie.items()},
                     "lote_750": {k: v[base.index(750)] for k, v in serie.items()}}
    tot = V["ingestao"]["total_min"]
    V["ingestao"]["razao_cascade_conv"] = tot["cascade"] / tot["conv"]
    V["ingestao"]["razao_remerge_conv"] = tot["remerge"] / tot["conv"]
    V["ingestao"]["razao_remerge_cascade"] = tot["remerge"] / tot["cascade"]
    V["ingestao"]["razao_lote750_cascade"] = V["ingestao"]["lote_750"]["cascade"] / V["ingestao"]["lote_750"]["conv"]


# ---------------------------------------------------------------- values not in the CSVs
V["registro_execucao"] = {
    "_fonte": "D:/strobe_v2_linux_20261016/REGISTRO_EXECUCAO.md and PACOTE_ARTIGO.md (measured, not in CSV)",
    "q10_pico_memoria_vcfgz_GB": 5.90, "q10_pico_memoria_bcf_GB": 3.26,
    "sitio_81_alelos_MB": 319, "max_alelos_alt": 305, "sitios_mais_100_alelos": 10,
    # v3 joint BCF N3202, counted on 5 Dec 2026 by ~/strobe_v3/contar_sitios_joint.sh
    "sitios_joint": 1963481, "colunas_parquet": 55, "campos_info": 24, "campos_format": 24,
    "colunas_parquet_v1": 12, "v1_razao_publicada": 5.6,
    "v1_erro_q4_pct": 2.67, "v1_erro_q5_pct": 6.58, "hemizigotos_por_amostra": 747,
    "cpu": "Intel Core i5-14500T, 20 threads", "ram_GB": 16, "duckdb": "1.5.3",
    "bcftools": "1.22", "htslib": "1.22.1", "pyarrow": "24.0.0", "python": "3.14.4",
    "os": "Ubuntu 26.04 LTS", "duckdb_memory_limit_GB": 4, "horas_campanha": 16.0}

_pico = {}
for r in ler("bcftools_raw.csv"):
    if (r.get("maxrss_kb") and r["query"] == "Q10_idr_baf" and int(r["N"]) == ESCALAS[-1]
            and int(r["rep"]) <= REPS_BCF and r["valida"] == "1"):
        _pico.setdefault(r["backend"], []).append(int(r["maxrss_kb"]) / 1024 ** 2)
if _pico:
    V["registro_execucao"]["q10_pico_memoria_vcfgz_GB"] = round(max(_pico["vcfgz"]), 2)
    V["registro_execucao"]["q10_pico_memoria_bcf_GB"] = round(max(_pico["bcf"]), 2)
    V["registro_execucao"]["_fonte_memoria"] = "maxrss_kb in bcftools_raw.csv (this campaign)"
# ---------------------------------------------------------------- large batches (Amendment 6)
if TEM_INGESTAO and (DADOS_ING / "ingestao_grande.csv").exists():
    _g = list(csv.DictReader(open(DADOS_ING / "ingestao_grande.csv", newline="", encoding="utf-8")))
    _col = {"conv": "parquet_conversao_s", "dep": "parquet_deposito_s", "remerge": "vcfgz_remerge_s",
            "cascade": "vcfgz_cascade_s", "bcf": "bcf_s"}
    V["ingestao_grande"] = {}
    for _np in sorted({int(r["n_para"]) for r in _g}):
        _rs = [r for r in _g if int(r["n_para"]) == _np]
        _m = {k: st.median(float(r[c]) for r in _rs) for k, c in _col.items()}
        V["ingestao_grande"][str(_np)] = {
            "reps": len(_rs), "metodo_remerge": sorted({r["remerge_metodo"] for r in _rs}),
            "mediana_s": _m,
            "min_s": {k: min(float(r[c]) for r in _rs) for k, c in _col.items()},
            "max_s": {k: max(float(r[c]) for r in _rs) for k, c in _col.items()},
            "amplitude_rel_pct": {k: (max(float(r[c]) for r in _rs) - min(float(r[c]) for r in _rs)) / _m[k] * 100
                                  for k, c in _col.items() if k != "dep"},
            "cascade_sobre_conv": _m["cascade"] / _m["conv"], "remerge_sobre_conv": _m["remerge"] / _m["conv"]}

# ---------------------------------------------------------------- warm-cache control (protocol 4.3, Amendment 7)
if (DADOS / "duckdb_quente.csv").exists() and (DADOS / "bcftools_raw_quente.csv").exists():
    _nq = str(ESCALAS[-1])
    _dq = {r["query"]: float(r["tempo_mediana_s"]) for r in ler("duckdb_quente.csv") if r["N"] == _nq}
    _bq = {(r["query"], r["backend"]): float(r["tempo_s"]) for r in ler("bcftools_raw_quente.csv")
           if r["N"] == _nq and r["rep"] == "1" and r["valida"] == "1"}
    _ganho_duck = {q: lat[q]["duckdb"]["t"][_nq] / _dq[q] for q in QUERIES}
    # Amendment 8b: warm-cache Q5 measured again with the corrected command (one repetition)
    _q5q = DADOS / "bcftools_raw_q5c_quente.csv"
    _q5_quente = "original"
    if q5c() and _q5q.exists():
        _nv = {r["backend"]: r for r in _csv(_q5q)
               if r["query"] == "Q5_singletons" and r["N"] == _nq and r["rep"] == "1" and r["valida"] == "1"}
        assert set(_nv) == {"vcfgz", "bcf"}, ("warm corrected Q5 incomplete", sorted(_nv))
        for b in ("vcfgz", "bcf"):
            assert _nv[b]["result_count"] == q5c()[(_nq, b, "1")]["result_count"], ("warm answer differs", b)
            _bq[("Q5_singletons", b)] = float(_nv[b]["tempo_s"])
        _q5_quente = "corrected"
    # cold time of the same command: without Amendment 8b, the warm-cache control of Q5 is the original command
    _frio = {(q, b): lat[q][b]["t"][_nq] for q in QUERIES for b in ("vcfgz", "bcf")}
    if q5c() and _q5_quente == "original":
        for b in ("vcfgz", "bcf"):
            _frio[("Q5_singletons", b)] = st.median(float(r["tempo_s"]) for r in Q5_ORIG[(int(_nq), b)])
    _razao_bcf = {f"{q}|{b}": _bq[(q, b)] / _frio[(q, b)] for q in QUERIES for b in ("vcfgz", "bcf")}
    V["cache_quente"] = {
        "N": int(_nq), "duckdb_reps": 3, "bcftools_reps": 1, "q5_comando_bcftools": _q5_quente,
        "duckdb_s": _dq, "bcftools_s": {f"{q}|{b}": v for (q, b), v in _bq.items()},
        "duckdb_frio_sobre_quente": _ganho_duck,
        "duckdb_ganho_min": min(_ganho_duck.values()), "duckdb_ganho_max": max(_ganho_duck.values()),
        "duckdb_ganho_mediana": st.median(_ganho_duck.values()),
        "bcftools_quente_sobre_frio": _razao_bcf,
        "bcftools_razao_min": min(_razao_bcf.values()), "bcftools_razao_max": max(_razao_bcf.values()),
        "bcftools_razao_mediana": st.median(_razao_bcf.values()),
        # remaining gap in the scans with warm cache (bcftools/DuckDB), 8 non-positional queries
        "varredura_razao_min": min(_bq[(q, b)] / _dq[q] for q in QUERIES[2:10] for b in ("vcfgz", "bcf")),
        "varredura_razao_max": max(_bq[(q, b)] / _dq[q] for q in QUERIES[2:10] for b in ("vcfgz", "bcf")),
    }
# ---------------------------------------------------------------- local QC limits (section 3.6)
QC_METRICAS = [("n_variantes", "Variants per sample (Q6)"), ("het_hom_auto", "Het/hom ratio, autosomes"),
               ("titv", "Ti/Tv ratio, SNVs"), ("idr_baf", "Allele-fraction spread, IDR (Q10)")]
QC_PARTES = ["AFR", "AMR", "EAS", "EUR", "SAS"]


def limites_ep28(x, reps=2000, semente=20261204):
    """Nonparametric 2.5th and 97.5th percentiles (rank p(n+1), CLSI EP28) with 90% bootstrap CIs."""
    x = np.sort(np.asarray(x, dtype=float))

    def perc(v, q):
        r = q * (len(v) + 1) - 1
        r = min(max(r, 0), len(v) - 1)
        i = int(math.floor(r))
        j = min(i + 1, len(v) - 1)
        return v[i] + (r - i) * (v[j] - v[i])

    rng = np.random.default_rng(semente)
    bi, bs = [], []
    for _ in range(reps):
        b = np.sort(rng.choice(x, size=len(x), replace=True))
        bi.append(perc(b, 0.025))
        bs.append(perc(b, 0.975))
    return {"n": int(len(x)), "inf": perc(x, 0.025), "sup": perc(x, 0.975),
            "inf_ic90": [float(np.percentile(bi, 5)), float(np.percentile(bi, 95))],
            "sup_ic90": [float(np.percentile(bs, 5)), float(np.percentile(bs, 95))],
            "mediana": float(np.median(x))}


QC = None
if (DADOS / "qc_por_amostra.csv").exists():
    QC = list(csv.DictReader(open(DADOS / "qc_por_amostra.csv", newline="", encoding="utf-8")))
    _t = list(csv.DictReader(open(DADOS / "qc_por_amostra_tempo.csv", newline="", encoding="utf-8")))[0]
    V["qc_local"] = {"N": len(QC), "segundos_duckdb": float(_t["segundos"]), "threads": int(_t["threads"]),
                     "metricas": {}}
    for _m, _ in QC_METRICAS:
        _todos = [float(r[_m]) for r in QC if r[_m] != ""]
        _ent = {"todos": limites_ep28(_todos)}
        for _s in QC_PARTES:
            _ent[_s] = limites_ep28([float(r[_m]) for r in QC if r[_m] != "" and r["superpopulation"] == _s])
        # samples outside the limits of their own superpopulation, and outside the pooled limits
        _ent["fora_proprio"] = sum(1 for r in QC if r[_m] != "" and not (
            _ent[r["superpopulation"]]["inf"] <= float(r[_m]) <= _ent[r["superpopulation"]]["sup"]))
        _ent["fora_conjunto_por_sp"] = {_s: sum(1 for r in QC if r[_m] != "" and r["superpopulation"] == _s and not (
            _ent["todos"]["inf"] <= float(r[_m]) <= _ent["todos"]["sup"])) for _s in QC_PARTES}
        V["qc_local"]["metricas"][_m] = _ent

V["fontes"]["ingestao"] = f"{DADOS_ING} (campaign {ing[0]['campanha']})" if TEM_INGESTAO else "not measured yet"

# each remeasured cell appears once per read of its file; keep one entry per cell
V["remedicoes"] = list({(r["arquivo"], r["N"], r["query"], r.get("backend", ""), r["rep"]): r
                        for r in REMEDIDAS}.values())
(FIG / "valores.json").write_text(json.dumps(V, indent=1, ensure_ascii=False), encoding="utf-8")


# ================================================================= figures
# Three multi-panel figures for the paper plus one supplementary figure:
#   Figure 1  study design (A) and disk size (B, C)
#   Figure 2  query time for four representative queries (A), time ratio (B),
#             scaling exponent (C) and agreement of answers (D)
#   Figure 3  incremental ingestion (A, B)
#   Figure S1 query time for all eleven queries
for antigo in ("Figure_3_Ingestion.png", "Figure_S1_Query_Time_All.png", "Figure_S2_Query_Time_Values.png",
               "Figure_2_Disk_Size.png", "Figure_3_Latency_Scaling.png", "Figure_4_Speedup_Exponent.png",
               "Figure_5_Equivalence.png", "Figure_6_Ingestion.png"):
    (FIG / antigo).unlink(missing_ok=True)

ROTULOS_N = {100: "100", 250: "250", 500: "500", 1000: "1,000", 2000: "2,000", 3202: "3,202"}
CURTOS_N = {100: "100", 250: "250", 500: "500", 1000: "1k", 2000: "2k", 3202: "3.2k"}


def num_simples(v):
    """1000 -> '1,000', 0.01 -> '0.01': numbers a reader does not have to decode."""
    if v >= 1:
        return f"{v:,.0f}"
    return f"{v:.3f}".rstrip("0").rstrip(".")


def eixo_log_simples(ax, eixo="y", ticks=None):
    alvo = ax.yaxis if eixo == "y" else ax.xaxis
    if ticks is not None:
        (ax.set_yticks if eixo == "y" else ax.set_xticks)(ticks)
    alvo.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: num_simples(v)))
    alvo.set_minor_formatter(matplotlib.ticker.NullFormatter())


_todos = [t for t in tempo.values() if t > 0]
LAT_LIM = (10 ** math.floor(math.log10(min(_todos))), 10 ** math.ceil(math.log10(max(_todos))))
LAT_TICKS = [10 ** e for e in range(round(math.log10(LAT_LIM[0])), round(math.log10(LAT_LIM[1])) + 1)]


def marcar(fig):
    if MARCA:
        topo = max(ax.get_position().y1 for ax in fig.axes)
        fig.text(0.5, topo + 0.065, MARCA, ha="center", va="bottom", fontsize=8, color="#B00020", weight="bold")


def letra(ax, s, x=-0.14, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11, weight="bold", va="bottom")


def caixa(ax, x, y, w, h, texto, cor="#F2F2F2", borda="#4D4D4D", peso="normal", fs=7.4):
    ax.add_patch(matplotlib.patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                                                   fc=cor, ec=borda, lw=0.9))
    ax.text(x + w / 2, y + h / 2, texto, ha="center", va="center", fontsize=fs, weight=peso, linespacing=1.35)


def seta(ax, x0, y0, x1, y1):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#4D4D4D"))


def painel_desenho(ax):
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 128)
    ax.axis("off")
    c = V["coorte"]
    escalas_txt = ", ".join(ROTULOS_N.get(n, str(n)) for n in ESCALAS)
    caixa(ax, 6, 118, 88, 8, f"1000 Genomes Project, reanalyzed with DRAGEN v4.4 (AWS Open Data)\n"
          f"{c['n']:,} samples, 5 superpopulations, {c['populacoes']} populations; exome targets only",
          cor="#E8F1F8", borda=COR["duckdb"], peso="bold")
    seta(ax, 50, 117, 50, 112)
    caixa(ax, 3, 102, 94, 9, "Same content in every representation: 24 INFO + 24 FORMAT fields\n"
          f"Sub-cohorts N = {escalas_txt}")
    for x0 in (17, 50, 83):
        seta(ax, 50, 101, x0, 95)
    caixa(ax, 2, 81, 30, 13, "Parquet, one file per sample\n55 columns\nqueried with DuckDB (SQL)",
          cor="white", borda=COR["duckdb"])
    caixa(ax, 35, 81, 30, 13, "Joint VCF.gz (one file)\nindexed (tabix/CSI)\nqueried with bcftools + awk",
          cor="white", borda=COR["vcfgz"])
    caixa(ax, 68, 81, 30, 13, "Joint BCF (one file)\nindexed (CSI)\nqueried with bcftools + awk",
          cor="white", borda=COR["bcf"])
    for x0 in (17, 50, 83):
        seta(ax, x0, 80, x0, 75)
    # query list (former Table 1), grouped by access pattern
    ax.add_patch(matplotlib.patches.FancyBboxPatch((2, 25), 96, 48, boxstyle="round,pad=0.4,rounding_size=1.2",
                                                   fc="#F2F2F2", ec="#4D4D4D", lw=0.9))
    ax.text(50, 70.5, "Eleven queries in five access patterns", ha="center", va="center", fontsize=7.6,
            weight="bold")
    y = 66.5
    for grupo, qs in GRUPOS:
        ax.text(4, y, grupo, ha="left", va="center", fontsize=6.9, weight="bold",
                color=COR["vcfgz"] if grupo == "Positional" else "black")
        for q in qs:
            ax.text(21, y, CURTO[q], ha="left", va="center", fontsize=6.9, weight="bold")
            ax.text(26.5, y, PERGUNTA[q], ha="left", va="center", fontsize=6.9)
            y -= 3.55
        y -= 0.9
    seta(ax, 50, 24.5, 50, 16)
    caixa(ax, 2, 1, 30, 13, "Disk size", cor="white", borda=COR["verde"], peso="bold")
    reps_txt = "3 repetitions per size" if REPS_BCF == 3 else f"DuckDB 3 reps, bcftools {REPS_BCF}"
    caixa(ax, 35, 1, 30, 13, f"Query time, cold page cache\n{reps_txt}\nexponent k in t = a N^k",
          cor="white", borda=COR["verde"], peso="bold")
    caixa(ax, 68, 1, 30, 13, "Concordance of answers;\nincremental ingestion\n(batches of 25)",
          cor="white", borda=COR["verde"], peso="bold")


SERIES_TAM = [("vcfgz_persample_bytes", "Per-sample VCF.gz", COR["persample"], "o"),
              ("parquet_full_bytes", "Parquet, 55 columns", COR["duckdb"], "s"),
              ("joint_bcf_bytes", "Joint BCF", COR["bcf"], "^"),
              ("joint_vcfgz_bytes", "Joint VCF.gz", COR["vcfgz"], "D")]


def painel_tamanho_curva(ax):
    for chave, rot, cor, m in SERIES_TAM:
        if not any(tam[n].get(chave) for n in ESCALAS):
            continue
        ax.plot(ESCALAS, [tam[n][chave] for n in ESCALAS], marker=m, color=cor, label=rot, lw=1.3, ms=4.5,
                ls="--" if "v1" in chave else "-")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(ESCALAS, [ROTULOS_N.get(n, str(n)) for n in ESCALAS], fontsize=6.5, rotation=45)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.tick_params(axis="x", which="minor", length=0)
    eixo_log_simples(ax, "y", [0.1, 0.2, 0.5, 1, 2, 5, 10, 20])
    ax.set_ylim(0.15, 15)
    ax.set_xlabel("Cohort size, N")
    ax.set_ylabel("Size on disk (GB)")
    ax.legend(frameon=False, fontsize=6.2, loc="lower right")


def painel_tamanho_barras(ax):
    ordem = [k for k, *_ in SERIES_TAM if t3.get(k)]
    nomes = {"vcfgz_persample_bytes": "Per-sample\nVCF.gz", "parquet_full_bytes": "Parquet\n55 col",
             "joint_bcf_bytes": "Joint\nBCF", "joint_vcfgz_bytes": "Joint\nVCF.gz", "parquet_v1_bytes": "Parquet\n12 col"}
    cores = {k: c for k, _, c, _ in SERIES_TAM}
    vals = [t3[k] for k in ordem]
    barras = ax.bar(range(len(ordem)), vals, color=[cores[k] for k in ordem], width=0.65)
    for b, v in zip(barras, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.15, f"{v:.2f}", ha="center", fontsize=7)
    ax.set_xticks(range(len(ordem)), [nomes[k] for k in ordem], fontsize=6.0)
    ax.set_ylabel(f"Size at N = {ROTULOS_N[ESCALAS[-1]]} (GB)")
    ax.set_ylim(0, max(vals) * 1.15)


def painel_latencia(ax, q, rotulo_y=True, mostrar_x=True):
    for b, m in (("vcfgz", "D"), ("bcf", "^"), ("duckdb", "s")):
        ax.plot(ESCALAS, [tempo[(b, q, n)] for n in ESCALAS], marker=m, ms=3.2, lw=1.2, color=COR[b],
                label=ROTULO[b])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(*LAT_LIM)
    eixo_log_simples(ax, "y", LAT_TICKS)
    ax.set_title(TITULO[q], fontsize=7.2, loc="left", color=COR["vcfgz"] if q in posicionais else "black")
    ax.set_xticks(ESCALAS, [CURTOS_N.get(n, str(n)) for n in ESCALAS], fontsize=5.8, rotation=45)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.tick_params(axis="x", which="minor", length=0)
    ax.tick_params(axis="x", labelbottom=True)
    ax.tick_params(axis="y", labelsize=6.2)
    ax.grid(True, which="major", color="#EEEEEE", lw=0.5)
    if rotulo_y:
        ax.set_ylabel("Median time (s)", fontsize=7.5)
    if mostrar_x:
        ax.set_xlabel("Cohort size, N", fontsize=7.5)


def painel_tempo_n(ax):
    """Median time at the largest N for every query and tool; ratio bcftools(VCF.gz)/DuckDB at the right."""
    nmax = str(ESCALAS[-1])
    y = np.arange(len(ORDEM))
    for i, q in enumerate(ORDEM):
        vs = [tempo[(b, q, ESCALAS[-1])] for b in ("duckdb", "vcfgz", "bcf")]
        ax.plot([min(vs), max(vs)], [i, i], color=COR["linha"], lw=1.0, zorder=1)
    for b, m in (("vcfgz", "D"), ("bcf", "^"), ("duckdb", "s")):
        ax.scatter([tempo[(b, q, ESCALAS[-1])] for q in ORDEM], y, color=COR[b], marker=m, s=20, zorder=3,
                   label=ROTULO[b])
    ax.set_xscale("log")
    ax.set_xlim(0.1, 300000)
    eixo_log_simples(ax, "x", [0.1, 1, 10, 100, 1000, 10000])
    ax.set_yticks(y, [TITULO[q] for q in ORDEM], fontsize=6.4)
    for tk, q in zip(ax.get_yticklabels(), ORDEM):
        tk.set_color(COR["vcfgz"] if q in posicionais else "black")
    ax.invert_yaxis()
    for i, q in enumerate(ORDEM):
        r = lat[q]["speedup_vcfgz"][nmax]
        txt = f"×{r:,.0f}" if r >= 10 else f"×{r:.2f}"
        ax.text(0.985, i, txt, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.2,
                color=COR["vcfgz"] if r < 1 else "black")
    ax.text(0.985, -1.25, "VCF.gz /\nDuckDB", transform=ax.get_yaxis_transform(), ha="right", va="center",
            fontsize=5.8, color=COR["cinza"], linespacing=1.0)
    ax.set_ylim(len(ORDEM) - 0.5, -2.0)
    ax.grid(True, axis="x", which="major", color="#EEEEEE", lw=0.5)
    ax.set_xlabel(f"Median time at N = {ROTULOS_N[ESCALAS[-1]]} (s)", fontsize=7.2)


def painel_k(ax):
    larg = 0.26
    yq = np.arange(len(ORDEM))
    for j, b in enumerate(("duckdb", "vcfgz", "bcf")):
        ax.barh(yq + (j - 1) * larg, [lat[q][b]["k"] for q in ORDEM], height=larg, color=COR[b], label=ROTULO[b])
    ax.axvline(1, color=COR["cinza"], lw=0.8, ls="--")
    ax.set_yticks(yq, [CURTO[q] for q in ORDEM], fontsize=6.8)
    ax.invert_yaxis()
    ax.set_xlabel("Scaling exponent k (time ∝ N^k)", fontsize=7.2)
    ax.set_xlim(0, 2.0)


ESTILO_EQ = {"Q8_high_vaf": (COR["vcfgz"], "D"), "Q5_singletons": (COR["persample"], "o"),
             "Q4_carriers": (COR["duckdb"], "s"), "Q7_pop_join": (COR["v1"], "v"),
             "Q11_pop_freq": (COR["bcf"], "^"), "Q2_panel": (COR["verde"], "<"), "Q3_hom_alt": ("#999999", ">")}


def painel_concordancia(ax):
    """Concordance of DuckDB with bcftools (VCF.gz and BCF gave identical answers), % of the joint-file answer."""
    m = np.array([[100 - eq[q][str(n)]["div_pct"] for n in ESCALAS] for q in ORDEM])
    exato = np.array([[eq[q][str(n)]["duckdb"] == eq[q][str(n)]["vcfgz"] for n in ESCALAS] for q in ORDEM])
    cores = np.where(exato, 1.0, 0.45)
    ax.imshow(cores, cmap=matplotlib.colors.LinearSegmentedColormap.from_list("c", ["#FFFFFF", COR["verde"]]),
              vmin=0, vmax=1, aspect="auto")
    for i, q in enumerate(ORDEM):
        for j, n in enumerate(ESCALAS):
            if exato[i, j]:
                ax.text(j, i, "100", ha="center", va="center", fontsize=6.4, color="white", weight="bold")
            else:
                d = eq[q][str(n)]["duckdb"] - eq[q][str(n)]["vcfgz"]
                ax.text(j, i, f"{math.floor(m[i, j] * 1e4) / 1e4:.4f}" + f"\n({d:+d})", ha="center", va="center",
                        fontsize=5.4, color="black", linespacing=1.0)
    ax.set_xticks(range(len(ESCALAS)), [ROTULOS_N.get(n, str(n)) for n in ESCALAS], fontsize=7)
    ax.set_yticks(range(len(ORDEM)), [TITULO[q] for q in ORDEM], fontsize=6.4)
    ax.set_xlabel("Cohort size, N", fontsize=7.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(len(ESCALAS) + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(len(ORDEM) + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="minor", length=0)


EST_ING = [("remerge", "Joint VCF.gz, rebuild from all files", COR["vcfgz"], "--"),
           ("cascade", "Joint VCF.gz, merge batch into joint", COR["vcfgz"], "-"),
           ("bcf", "Joint BCF, re-encode the updated joint (extra step)", COR["bcf"], "-"),
           ("conv", "Parquet, convert batch", COR["duckdb"], "-"),
           ("dep", "Parquet, copy ready files", COR["v1"], ":")]


def painel_ingestao_lote(ax):
    for k_, rot, cor, ls in EST_ING:
        ax.plot(npara, serie[k_], color=cor, ls=ls, lw=1.4, label=rot)
    G = V.get("ingestao_grande", {})
    if G:
        ns = sorted(G, key=int)
        for k_, rot, cor, ls in EST_ING:
            if k_ == "dep":
                continue
            x = [int(n) for n in ns]
            y = [G[n]["mediana_s"][k_] for n in ns]
            lo = [G[n]["mediana_s"][k_] - G[n]["min_s"][k_] for n in ns]
            hi = [G[n]["max_s"][k_] - G[n]["mediana_s"][k_] for n in ns]
            ax.errorbar(x, y, yerr=[lo, hi], fmt="o", ms=3.6, color=cor, mfc="white" if ls == "--" else cor,
                        mew=1.1, elinewidth=0.9, capsize=1.8)
        ax.axvline(npara[-1] * 1.4, color="#BBBBBB", lw=0.6, ls=":")
        ax.text(4100, 0.03, "3 repetitions" + chr(10) + "(range bars)", fontsize=5.8, color="#666666",
                va="bottom", ha="right")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(20, 4200)
    ax.set_ylim(0.02, 8000)
    ax.set_xticks([25, 100, 250, 500, 1000, 2000, 3202], ["25", "100", "250", "500", "1,000", "2,000", chr(10) + "3,202"],
                  fontsize=6.6)
    ax.minorticks_off()
    ax.set_xlabel("Cohort size after the batch, N")
    ax.set_ylabel("Time to add 25 samples (s)")
    ax.legend(frameon=False, fontsize=6.2, loc="upper left")


def painel_ingestao_total(ax):
    ordem_t = ["conv", "cascade", "remerge"]
    nomes_t = {"conv": "Parquet,\nconvert", "cascade": "Joint VCF.gz,\nmerge batch", "remerge": "Joint VCF.gz,\nrebuild"}
    cores_t = {"conv": COR["duckdb"], "cascade": COR["vcfgz"], "remerge": "#F0A27A"}
    vt = [tot[k] for k in ordem_t]
    bb = ax.bar(range(3), vt, color=[cores_t[k] for k in ordem_t], width=0.6)
    for b, v in zip(bb, vt):
        ax.text(b.get_x() + b.get_width() / 2, v + max(vt) * 0.02, f"{v:.0f} min", ha="center", fontsize=7)
    ax.set_xticks(range(3), [nomes_t[k] for k in ordem_t], fontsize=7)
    ax.set_ylabel(f"Total time from 0 to {npara[-1]:,} samples (min)")
    ax.set_ylim(0, max(vt) * 1.15)


# ---- Figure 1: design (A) and disk size (B, C)
fig = plt.figure(figsize=(7.2, 10.4))
gs = fig.add_gridspec(2, 2, height_ratios=[2.5, 1], width_ratios=[1.2, 1], hspace=0.22, wspace=0.32)
a = fig.add_subplot(gs[0, :])
painel_desenho(a)
letra(a, "A", x=-0.02, y=0.98)
b = fig.add_subplot(gs[1, 0])
painel_tamanho_curva(b)
letra(b, "B")
c_ = fig.add_subplot(gs[1, 1])
painel_tamanho_barras(c_)
letra(c_, "C")
marcar(fig)
fig.savefig(FIG / "Figure_1_Design_and_Size.png")
plt.close(fig)

# ---- Figure 2 (full page): time by size for all eleven queries (A), time at the largest N (B), exponent (C)
fig = plt.figure(figsize=(7.4, 10.8))
gs0 = fig.add_gridspec(2, 1, height_ratios=[1.85, 1], hspace=0.2)
gsa = gs0[0].subgridspec(3, 4, hspace=0.62, wspace=0.38)
eixos_a = []
for i, q in enumerate(ORDEM):
    ax = fig.add_subplot(gsa[i // 4, i % 4], sharey=eixos_a[0] if eixos_a else None,
                         sharex=eixos_a[0] if eixos_a else None)
    painel_latencia(ax, q, rotulo_y=(i % 4 == 0), mostrar_x=(i >= 7))
    ax.tick_params(axis="y", labelleft=True)
    eixos_a.append(ax)
letra(eixos_a[0], "A", x=-0.5, y=1.12)
leg = fig.add_subplot(gsa[2, 3])
leg.axis("off")
h, l_ = eixos_a[0].get_legend_handles_labels()
leg.legend(h[::-1], l_[::-1], frameon=False, loc="center", fontsize=7.2, title="Representation",
           title_fontsize=7.4)
gsb = gs0[1].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.25)
b = fig.add_subplot(gsb[0])
painel_tempo_n(b)
letra(b, "B", x=-0.72, y=1.03)
c_ = fig.add_subplot(gsb[1])
painel_k(c_)
letra(c_, "C", x=-0.14, y=1.03)
marcar(fig)
fig.savefig(FIG / "Figure_2_Query_Performance.png")
plt.close(fig)

# ---- Figure 3 (full page): concordance (A), ingestion per batch (B), total ingestion time (C)
fig = plt.figure(figsize=(7.4, 9.4))
gs0 = fig.add_gridspec(2, 1, height_ratios=[1.15, 1], hspace=0.32)
gsa = gs0[0].subgridspec(1, 5)
a = fig.add_subplot(gsa[0, 1:])
painel_concordancia(a)
a.set_title("Concordance of DuckDB with bcftools (% of the joint-file answer; difference in alleles)",
            fontsize=7.4, loc="left")
letra(a, "A", x=-0.36, y=1.04)
if TEM_INGESTAO:
    gsb = gs0[1].subgridspec(1, 2, width_ratios=[1.45, 1], wspace=0.3)
    b = fig.add_subplot(gsb[0])
    painel_ingestao_lote(b)
    letra(b, "B")
    c_ = fig.add_subplot(gsb[1])
    painel_ingestao_total(c_)
    letra(c_, "C")
marcar(fig)
fig.savefig(FIG / "Figure_3_Concordance_and_Ingestion.png")
plt.close(fig)

# ---- Figure S1: every median time, with numbers (former Table S1), plus the warm-cache control
linhas = [(q, b) for q in ORDEM for b in ("duckdb", "vcfgz", "bcf")]
cq = V.get("cache_quente")
cols = [str(n) for n in ESCALAS] + (["quente"] if cq else [])
mat = np.full((len(linhas), len(cols)), np.nan)
for i_, (q, b) in enumerate(linhas):
    for j_, n in enumerate(ESCALAS):
        mat[i_, j_] = tempo[(b, q, n)]
    if cq:
        mat[i_, -1] = cq["duckdb_s"][q] if b == "duckdb" else cq["bcftools_s"].get(f"{q}|{b}", np.nan)
fig, ax = plt.subplots(figsize=(6.6, 8.6))
ax.imshow(np.log10(mat), cmap="YlOrRd", aspect="auto", vmin=-2, vmax=4)
for i_ in range(mat.shape[0]):
    for j_ in range(mat.shape[1]):
        v = mat[i_, j_]
        if np.isnan(v):
            continue
        s = f"{v:,.0f}" if v >= 99.95 else (f"{v:.1f}" if v >= 9.995 else f"{v:.2f}")
        ax.text(j_, i_, s, ha="center", va="center", fontsize=6.2, color="white" if v >= 300 else "black")
nomes_b = {"duckdb": "DuckDB", "vcfgz": "VCF.gz", "bcf": "BCF"}
ax.set_yticks(range(len(linhas)), [f"{CURTO[q]}  {nomes_b[b]}" if b == "duckdb" else nomes_b[b]
                                   for q, b in linhas], fontsize=6.4)
rot_cols = [ROTULOS_N.get(int(c), c) for c in cols[:len(ESCALAS)]] + (
    [f"{ROTULOS_N[ESCALAS[-1]]}\nwarm cache"] if cq else [])
ax.set_xticks(range(len(cols)), rot_cols, fontsize=7)
ax.xaxis.tick_top()
ax.set_xlabel("Cohort size, N (cold page cache unless marked)", fontsize=7.5)
ax.xaxis.set_label_position("top")
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
for k_ in range(1, len(ORDEM)):
    ax.axhline(3 * k_ - 0.5, color="white", lw=2.2)
if cq:
    ax.axvline(len(ESCALAS) - 0.5, color="white", lw=2.2)
fig.text(0.5, 0.04, "Median time (s); DuckDB and cold bcftools n = 3, warm bcftools n = 1. "
         "Color scale logarithmic, 0.01 to 10,000 s.", ha="center", fontsize=6.6, color=COR["cinza"])
marcar(fig)
fig.savefig(FIG / "Figure_S1_Query_Time_Values.png")
plt.close(fig)

# ---- Figure 4: local quality-control limits per sample (section 3.6), only when the per-sample run exists
if QC:
    fig, eixos = plt.subplots(2, 2, figsize=(7.2, 6.4))
    rng_j = np.random.default_rng(1)
    for ax, (m_, rot) in zip(eixos.ravel(), QC_METRICAS):
        ent = V["qc_local"]["metricas"][m_]
        for i_, s_ in enumerate(QC_PARTES):
            y = np.array([float(r[m_]) for r in QC if r[m_] != "" and r["superpopulation"] == s_])
            ax.scatter(i_ + rng_j.uniform(-0.28, 0.28, len(y)), y, s=2.2, color=COR["duckdb"], alpha=0.35, lw=0)
            e = ent[s_]
            for lim in ("inf", "sup"):
                ax.plot([i_ - 0.36, i_ + 0.36], [e[lim]] * 2, color=COR["vcfgz"], lw=1.3)
        for lim in ("inf", "sup"):
            ax.axhline(ent["todos"][lim], color=COR["cinza"], lw=0.8, ls="--")
        ax.set_xticks(range(len(QC_PARTES)), QC_PARTES, fontsize=7)
        ax.set_title(rot, fontsize=8, loc="left")
    letra(eixos[0, 0], "A")
    letra(eixos[0, 1], "B")
    letra(eixos[1, 0], "C")
    letra(eixos[1, 1], "D")
    fig.text(0.5, 0.01, "Points: samples. Solid lines: 2.5th and 97.5th percentiles per superpopulation; "
             "dashed: pooled cohort.", ha="center", fontsize=6.8, color=COR["cinza"])
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    marcar(fig)
    fig.savefig(FIG / "Figure_4_Local_QC_Limits.png")
    plt.close(fig)

print(json.dumps({"suite": V["suite_N3202"], "expoentes": V["expoentes"], "tam": V["tamanho_razoes_N3202"],
                  "eq": V["equivalencia_resumo"], "ing": {k: V["ingestao"][k] for k in
                  ("cruzamento_remerge_base", "cruzamento_cascade_base", "total_min", "conv_media_s", "conv_dp_s")}
                  if TEM_INGESTAO else None,
                  "cob": V["cobertura"], "disp": V["dispersao"], "coorte": V["coorte"]}, indent=1))
