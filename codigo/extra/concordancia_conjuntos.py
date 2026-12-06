#!/usr/bin/env python
"""Concordância conjunto a conjunto entre DuckDB/Parquet e bcftools/joint.

Para cada consulta, extrai a resposta completa dos dois lados (o conjunto de alelos,
ou o valor de cada amostra) e compara item a item. Usa os comandos e as consultas da
campanha v3, importados só para leitura; tudo o que escreve fica em ~/lakehouse_extra.

Uso: run_extra.sh python concordancia_conjuntos.py N [N ...]
Também gera, uma vez, o joint normalizado (norm -m -any -f) usado aqui e na medição
de tempo do bcftools sem a normalização embutida.
"""
import json
import os
import subprocess
import sys
import time
from array import array
from pathlib import Path

EXTRA = Path.home() / "lakehouse_extra"
CAMPANHA = Path.home() / "strobe_v3" / "codigo"
os.environ["RAIZ"] = str(EXTRA)          # qualquer escrita dos módulos da campanha cai aqui
sys.path.insert(0, str(CAMPANHA))
import duckdb  # noqa: E402
import numpy as np  # noqa: E402

import scripts.pipeline_noite as pn  # noqa: E402

pn.LH_NOVO = CAMPANHA / "parquet_full"   # Parquets da campanha, só leitura
(EXTRA / "logs").mkdir(parents=True, exist_ok=True)
TMP = EXTRA / "tmp"
TMP.mkdir(exist_ok=True)
REF = pn.REF_FA
BT = int(os.environ.get("BCF_THREADS", "2"))
SORT = f"LC_ALL=C sort -u -S 2G -T {TMP}"
CHAVE = f"cut -f1,2,4,5 | {SORT}"


def sh(cmd, saida=None):
    """Roda em bash com pipefail; levanta erro se algum elo falhar."""
    t0 = time.perf_counter()
    if saida:
        cmd = f"( {cmd} ) > {saida}"
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"rc={r.returncode}\n{cmd[:400]}\n{r.stderr[-2000:]}")
    return time.perf_counter() - t0


def norm_joint(n):
    """Joint normalizado uma vez: BCF e VCF.gz, com índice."""
    d = EXTRA / "norm"
    d.mkdir(exist_ok=True)
    bcf, vcf = d / f"N{n}.norm.bcf", d / f"N{n}.norm.vcf.gz"
    if not Path(str(bcf) + ".csi").exists():
        dt = sh(f"bcftools norm --threads 4 -m -any -f {REF} {pn.JOINT_BCF}/N{n}.bcf "
                f"-Ob -o {bcf}.tmp 2>{d}/N{n}.norm.log && mv {bcf}.tmp {bcf} && bcftools index {bcf}")
        print(f"N{n}: norm BCF {dt:.0f} s", flush=True)
    if not Path(str(vcf) + ".tbi").exists():
        dt = sh(f"bcftools view --threads 4 {bcf} -Oz -o {vcf}.tmp && mv {vcf}.tmp {vcf} "
                f"&& bcftools index -t {vcf}")
        print(f"N{n}: norm VCF.gz {dt:.0f} s", flush=True)
    return bcf


def lado_bcftools(n, ids, d, nbcf):
    orig = pn.JOINT_BCF / f"N{n}.bcf"
    ch, a, b = pn.BRCA1
    norm = pn.cadeia_norm()
    q5awk = Path(__file__).with_name("q5_singletons_chaves.awk")
    sps = pn._listas_superpop(ids[:n])
    vaf = pn.VAF_ALTA
    cmds = {
        # Q1, Q2 e Q11 filtram a região antes de normalizar, como na campanha
        "Q1_brca1": f"bcftools view -r {ch}:{a}-{b} {orig} -Ou | {norm} | bcftools view -H | {CHAVE}",
        "Q2_panel": f"bcftools view -R {pn.PANEL_BED} {orig} -Ou | {norm} | bcftools view -H | {CHAVE}",
        "Q3_hom_alt": f"bcftools view -H -G -i 'N_PASS(GT=\"AA\")>=1' {nbcf} | {CHAVE}",
        "Q4_carriers": f"bcftools view -H -G -i 'N_PASS(GT=\"alt\")>=1' {nbcf} | {CHAVE}",
        "Q5_singletons": (f"bcftools query -i 'GT=\"alt\"' -f '%CHROM:%POS:%REF:%ALT\\t[%SAMPLE,]\\n' {nbcf} "
                          f"| LC_ALL=C awk -f {q5awk} | tr ':' '\\t' | {SORT}"),
        "Q8_high_vaf": (f"bcftools view -H -G -i 'N_PASS(GT=\"alt\" & FORMAT/AD[:1] / "
                        f"(FORMAT/AD[:0] + FORMAT/AD[:1]) > {vaf})>=1' {nbcf} | {CHAVE}"),
        "Q7_pop_join": "{ " + " ".join(
            f"bcftools view -S {f} --force-samples {nbcf} -Ou | "
            f"bcftools view -H -G -i 'N_PASS(GT=\"alt\")>=1' | cut -f1,2,4,5 | sed 's/$/\\t{sp}/';"
            for sp, f in sorted(sps.items())) + f" }} | {SORT}",
        "Q11_pop_freq": "{ " + " ".join(
            f"bcftools view -S {f} --force-samples -R {pn.PANEL_BED} {orig} -Ou | {norm} | "
            f"bcftools view -H -G -i 'N_PASS(GT=\"alt\")>=1' | cut -f1,2,4,5 | sed 's/$/\\t{sp}/';"
            for sp, f in sorted(sps.items())) + f" }} | {SORT}",
        # por amostra: lidas do joint como guardado, sem normalização (como na campanha)
        "Q6_per_sample": (f"bcftools query -f '[%SAMPLE\\t%GT\\n]' {orig} | LC_ALL=C awk -F'\\t' "
                          f"'$2 ~ /(^|[\\/|])[1-9]/{{c[$1]++}} END{{for (s in c) print s\"\\t\"c[s]}}' | {SORT}"),
        "Q9_sex_check_x": (f"bcftools query -r chrX -f '[%SAMPLE\\t%GT\\n]' {orig} | "
                           f"LC_ALL=C awk -F'\\t' '{{a=$2; gsub(/\\|/,\"/\",a); n=split(a,p,\"/\"); "
                           f"if(n==2 && p[1]!=p[2]) {{het[$1]++; vis[$1]=1}} "
                           f"else if(p[1]!=\"0\" && p[1]!=\".\" && (n==1 || p[1]==p[2])) {{hom[$1]++; vis[$1]=1}}}} "
                           f"END{{for(s in vis) print s\"\\t\"het[s]+0\"\\t\"hom[s]+0}}' | {SORT}"),
        "Q10_idr_baf": (f"bcftools query -i 'GT=\"RA\"' -f '[%SAMPLE\\t%GT\\t%AD\\n]' {orig} | "
                        f"LC_ALL=C awk -F'\\t' '{{split($2, g, /[\\/|]/); i = (g[1]==\"0\") ? g[2] : g[1]; "
                        f"n = split($3, d, \",\"); if (i+1 > n) next; r = d[1]; a = d[i+1]; "
                        f"if (r==\".\" || a==\".\") next; t = r + a; if (t < 10) next; "
                        f"printf \"%s\\t%.6f\\n\", $1, a/t}}' | {sys.executable} {Path(__file__).resolve()} --idr"),
    }
    tempos = {}
    for q, c in cmds.items():
        alvo = d / f"bcf_{q}.tsv"
        if alvo.exists():
            continue
        tempos[q] = sh(c, f"{alvo}.tmp")
        os.replace(f"{alvo}.tmp", alvo)
        print(f"N{n} bcftools {q}: {tempos[q]:.0f} s", flush=True)
    return tempos


def lado_duckdb(n, ids, d):
    con = duckdb.connect()
    con.execute(f"SET threads={os.environ.get('THREADS_DUCK', '16')}; SET memory_limit='10GB'; "
                f"SET temp_directory='{TMP}/duck'; SET preserve_insertion_order=false")
    qs = dict(pn._queries_duckdb(ids))
    contagem_distinta = "SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo)) FROM ("
    contagem = "SELECT COUNT(*) FROM ("
    paths = [f"{pn.LH_NOVO}/{s}.parquet" for s in ids[:n]]
    amostra = "regexp_extract(filename,'/([^/]+)[.]parquet$',1)"
    sqls = {}
    for q in ("Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons",
              "Q7_pop_join", "Q8_high_vaf", "Q11_pop_freq"):
        s = qs[q](n)
        if s.startswith(contagem_distinta):
            s = "SELECT DISTINCT CHROM,POS,REF,alelo FROM (" + s[len(contagem_distinta):]
        elif s.startswith(contagem) and s.endswith(")"):
            s = s[len(contagem):-1]
        else:
            raise ValueError(f"forma inesperada em {q}: {s[:80]}")
        sqls[q] = s
    # Q5 também como "alelos com um só portador", que tolera um alelo repetido na amostra
    sqls["Q5b_um_portador"] = sqls["Q5_singletons"].replace(
        "HAVING COUNT(*)=1", "HAVING MIN(filename) = MAX(filename)")
    if sqls["Q5b_um_portador"] == sqls["Q5_singletons"]:
        raise ValueError("Q5b não difere da Q5")
    sqls["Q6_per_sample"] = (f"SELECT {amostra} AS s, COUNT(*) FROM read_parquet({pn._plist(ids, n)}, "
                             f"filename=true) WHERE {pn.GT_NAOREF_SQL} GROUP BY 1")
    sqls["Q9_sex_check_x"] = pn.sql_q9(paths)
    sqls["Q10_idr_baf"] = pn.sql_q10(paths)
    tempos = {}
    for q, s in sqls.items():
        alvo = d / f"duck_{q}.tsv"
        if alvo.exists():
            continue
        t0 = time.perf_counter()
        con.execute(f"COPY ({s}) TO '{alvo}.tmp' (FORMAT csv, DELIMITER '\t', HEADER false)")
        sh(f"{SORT} {alvo}.tmp -o {alvo} && rm {alvo}.tmp")
        tempos[q] = time.perf_counter() - t0
        print(f"N{n} duckdb {q}: {tempos[q]:.1f} s", flush=True)
    con.close()
    return tempos


def ler(p):
    return [l.split("\t") for l in Path(p).read_text().splitlines() if l]


def comparar(n, d):
    r = {}
    pares = [(q, q) for q in ("Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons",
                               "Q7_pop_join", "Q8_high_vaf", "Q11_pop_freq")]
    pares.append(("Q5b_um_portador", "Q5_singletons"))
    for qd, qb in pares:
        a = set(map(tuple, ler(d / f"duck_{qd}.tsv")))
        b = set(map(tuple, ler(d / f"bcf_{qb}.tsv")))
        so_d, so_b = sorted(a - b), sorted(b - a)
        r[qd] = {"duckdb": len(a), "bcftools": len(b), "ambos": len(a & b),
                 "so_duckdb": len(so_d), "so_bcftools": len(so_b),
                 "concordancia_pct": 100 * len(a & b) / max(len(a | b), 1),
                 "ex_so_duckdb": ["\t".join(x) for x in so_d[:30]],
                 "ex_so_bcftools": ["\t".join(x) for x in so_b[:30]]}
    # Q6: contagem de genótipos não referência por amostra
    a = {s: int(c) for s, c in ler(d / "duck_Q6_per_sample.tsv")}
    b = {s: int(c) for s, c in ler(d / "bcf_Q6_per_sample.tsv")}
    com = sorted(set(a) & set(b))
    dif = {s: a[s] - b[s] for s in com if a[s] != b[s]}
    difs = list(dif.values())
    r["Q6_per_sample"] = {"amostras_duckdb": len(a), "amostras_bcftools": len(b), "em_comum": len(com),
                          "iguais": len(com) - len(dif), "diferentes": len(dif),
                          "dif_min": min(difs, default=0), "dif_max": max(difs, default=0),
                          "dif_rel_max_pct": max((abs(v) / b[s] * 100 for s, v in dif.items()), default=0),
                          "total_duckdb": sum(a.values()), "total_bcftools": sum(b.values()),
                          "ex": dict(list(dif.items())[:30])}
    # Q9: razão het:hom no chrX por amostra e classificação abaixo do limiar
    a = {s: (float(v) if v not in ("", "NULL") else None) for s, v in ler(d / "duck_Q9_sex_check_x.tsv")}
    b = {}
    for s, het, hom in ler(d / "bcf_Q9_sex_check_x.tsv"):
        b[s] = int(het) / int(hom) if int(hom) > 0 else None
    com = sorted(set(a) & set(b))
    lim = pn.LIMIAR_XY
    cls = lambda v: v is not None and v < lim  # noqa: E731
    dval = [s for s in com if (a[s] is None) != (b[s] is None)
            or (a[s] is not None and abs(a[s] - b[s]) > 1e-9)]
    dcls = [s for s in com if cls(a[s]) != cls(b[s])]
    r["Q9_sex_check_x"] = {"amostras_duckdb": len(a), "amostras_bcftools": len(b), "em_comum": len(com),
                           "so_duckdb": sorted(set(a) - set(b))[:30], "so_bcftools": sorted(set(b) - set(a))[:30],
                           "valor_diferente": len(dval), "classe_diferente": len(dcls),
                           "abaixo_duckdb": sum(cls(v) for v in a.values()),
                           "abaixo_bcftools": sum(cls(v) for v in b.values()),
                           "ex": {s: [a[s], b[s]] for s in dval[:30]}}
    # Q10: IDR da BAF por amostra
    a = {s: float(v) for s, v in ler(d / "duck_Q10_idr_baf.tsv")}
    b = {s: float(v) for s, v in ler(d / "bcf_Q10_idr_baf.tsv")}
    com = sorted(set(a) & set(b))
    dmax = max((abs(a[s] - b[s]) for s in com), default=0)
    dq = [s for s in com if round(a[s], 3) != round(b[s], 3)]
    r["Q10_idr_baf"] = {"amostras_duckdb": len(a), "amostras_bcftools": len(b), "em_comum": len(com),
                        "dif_abs_max": dmax, "diferentes_a_0_001": len(dq),
                        "ex": {s: [a[s], b[s]] for s in dq[:30]}}
    return r


def idr_stdin():
    """Lê amostra<TAB>BAF e imprime amostra<TAB>IDR (p90 - p10, numpy linear), n >= 2."""
    por = {}
    for linha in sys.stdin:
        s, v = linha.rstrip("\n").split("\t")
        por.setdefault(s, array("d")).append(float(v))
    for s, v in por.items():
        if len(v) >= 2:
            x = np.frombuffer(v, dtype=np.float64)
            print(f"{s}\t{float(np.percentile(x, 90) - np.percentile(x, 10)):.12g}")


def main():
    if sys.argv[1:] == ["--idr"]:
        idr_stdin()
        return
    ids = pn.amostras()
    for n in map(int, sys.argv[1:]):
        d = EXTRA / "conc" / f"N{n}"
        d.mkdir(parents=True, exist_ok=True)
        nbcf = norm_joint(n)
        td = lado_duckdb(n, ids, d)
        tb = lado_bcftools(n, ids, d, nbcf)
        r = comparar(n, d)
        r["_tempos_extracao_s"] = {"duckdb": td, "bcftools": tb}
        (d / "resumo.json").write_text(json.dumps(r, indent=1, ensure_ascii=False))
        for q, v in r.items():
            if q.startswith("_"):
                continue
            curto = {k: x for k, x in v.items() if not k.startswith("ex")}
            print(f"N{n} {q}: {curto}", flush=True)


if __name__ == "__main__":
    main()
