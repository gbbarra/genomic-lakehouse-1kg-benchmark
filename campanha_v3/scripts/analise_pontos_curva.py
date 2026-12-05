#!/usr/bin/env python
"""
ANÁLISE DE DESENHO — quantos pontos de N a curva realmente precisa?

Pergunta: o benchmark v1 mediu 8 escalas (100..3202). Reduzir o número de pontos libera
orçamento de máquina para MAIS REPETIÇÕES nos pontos que ficam. Quanto se perde?

Método: usa os tempos já medidos na v1 (máquina-âncora). Para cada subconjunto candidato
de escalas, ajusta o modelo de escalonamento SOMENTE com esses pontos e mede o erro de
predição nos pontos omitidos. Calcula também o custo de máquina de cada desenho.

Somente leitura sobre o SSD.
"""
import csv
import itertools
from pathlib import Path

SSD = Path("/run/media/genomica/SSDLPGBB")
DARWIN = SSD / "lakehouse_local/resultados_darwin"

ESCALAS = [100, 500, 1000, 1500, 2000, 2500, 3000, 3202]


def mediana(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def carrega_bcftools():
    """{(query, backend): {N: tempo}} a partir dos CSVs da máquina-âncora."""
    out = {}
    # Q2 e Q6: coluna 'rep', várias linhas por N
    for arq, q in (("bcftools_q2_extra.csv", "Q2"), ("bcftools_q6_extra.csv", "Q6")):
        p = DARWIN / arq
        if not p.exists():
            continue
        acc = {}
        for r in csv.DictReader(p.open()):
            acc.setdefault((q, r["backend"]), {}).setdefault(int(r["N"]), []).append(float(r["time_s"]))
        for k, d in acc.items():
            out[k] = {n: mediana(v) for n, v in d.items()}
    # Q4/Q5/Q7: rep única
    p = DARWIN / "bcftools_q4q5q7_largeN.csv"
    if p.exists():
        acc = {}
        for r in csv.DictReader(p.open()):
            q = r["query"].split("_")[0]
            acc.setdefault((q, r["backend"]), {})[int(r["N"])] = float(r["time_s"])
        out.update(acc)
    return out


def _ols(xs, ys):
    n = len(xs)
    if n < 2:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den == 0:
        return None
    a = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
    return a, my - a * mx


def ajusta(ns, ts, modelo="potencia"):
    """modelo='linear'   -> t = a*N + b
       modelo='potencia' -> t = c*N^k  (ajuste OLS em log-log; natural p/ escalonamento)"""
    if modelo == "linear":
        f = _ols(list(ns), list(ts))
        return ("linear", f) if f else None
    import math
    pares = [(math.log(n), math.log(t)) for n, t in zip(ns, ts) if n > 0 and t > 0]
    if len(pares) < 2:
        return None
    f = _ols([p[0] for p in pares], [p[1] for p in pares])
    return ("potencia", f) if f else None


def _pred(fit, n):
    import math
    tipo, (a, b) = fit
    return a * n + b if tipo == "linear" else math.exp(b) * (n ** a)


def r2(dados, fit):
    ns = sorted(dados)
    ys = [dados[n] for n in ns]
    my = sum(ys) / len(ys)
    ss_t = sum((y - my) ** 2 for y in ys)
    ss_r = sum((y - _pred(fit, n)) ** 2 for n, y in zip(ns, ys))
    return 1 - ss_r / ss_t if ss_t > 0 else float("nan")


def erro_predicao(dados, subset, modelo="potencia"):
    """Ajusta só com `subset`; mede erro percentual absoluto nos pontos omitidos."""
    ns = sorted(dados)
    tr = [n for n in ns if n in subset]
    te = [n for n in ns if n not in subset]
    if len(tr) < 2 or not te:
        return None
    fit = ajusta(tr, [dados[n] for n in tr], modelo)
    if not fit:
        return None
    errs = []
    for n in te:
        real = dados[n]
        if real > 0:
            errs.append(abs(_pred(fit, n) - real) / real * 100)
    return (sum(errs) / len(errs), max(errs)) if errs else None


def custo(dados_todos, subset, reps):
    """Segundos de máquina para medir `subset` com `reps` repetições, somando todas as
    queries e backends do bcftools."""
    tot = 0.0
    for (q, bk), d in dados_todos.items():
        for n in subset:
            if n in d:
                tot += d[n] * reps
    return tot


def main():
    dados = carrega_bcftools()
    if not dados:
        print("ERRO: nenhum CSV de bcftools encontrado.")
        return

    print("=" * 78)
    print("CUSTO ATUAL DA VARREDURA bcftools (máquina-âncora, 1 repetição)")
    print("=" * 78)
    for (q, bk), d in sorted(dados.items()):
        tot = sum(d.values())
        print(f"  {q:>3} / {bk:<6}  {len(d)} pontos   total {tot/3600:6.2f} h")
    total_1rep = custo(dados, ESCALAS, 1)
    print(f"\n  VARREDURA COMPLETA, 8 pontos, 1 rep : {total_1rep/3600:.2f} h")
    print(f"  ...com 3 reps                       : {total_1rep*3/3600:.2f} h")

    print("\n" + "=" * 78)
    print("QUAL MODELO DESCREVE A CURVA? (R² com TODOS os 8 pontos)")
    print("=" * 78)
    print(f"\n  {'série':<16} {'R² linear':>11} {'R² potência':>13} {'expoente k':>12}")
    print("  " + "-" * 55)
    exps = []
    for (q, bk), d in sorted(dados.items()):
        if len(d) < 6:
            continue
        ns = sorted(d)
        ts = [d[n] for n in ns]
        fl, fp = ajusta(ns, ts, "linear"), ajusta(ns, ts, "potencia")
        if fl and fp:
            k = fp[1][0]
            exps.append(k)
            print(f"  {q + '/' + bk:<16} {r2(d, fl):>11.4f} {r2(d, fp):>13.4f} {k:>12.2f}")
    if exps:
        print(f"\n  expoente médio: N^{sum(exps)/len(exps):.2f}  "
              f"-> custo do bcftools é SUPERLINEAR; ajuste linear é o modelo errado")

    print("\n" + "=" * 78)
    print("QUANTO SE PERDE REDUZINDO PONTOS? (erro de predição nos N omitidos)")
    print("=" * 78)

    candidatos = {
        "8 pontos (v1)":            ESCALAS,
        "6 pontos":                 [100, 500, 1000, 2000, 3000, 3202],
        "5 pontos":                 [100, 500, 1500, 2500, 3202],
        "4 pontos":                 [100, 1000, 2000, 3202],
        "4 pontos (extremos+meio)": [100, 1500, 3000, 3202],
        "3 pontos":                 [100, 1600, 3202],
        "LOG 4 pts [100/500/1k/3202]":  [100, 500, 1000, 3202],
        "LOG 5 pts [+1500]":           [100, 500, 1000, 1500, 3202],
        "LOG 5 pts [+2000]":           [100, 500, 1000, 2000, 3202],
    }

    print(f"\n  {'desenho':<26} {'erro médio':>11} {'erro máx':>10}   custo 1rep   custo 3reps")
    print("  " + "-" * 74)
    for nome, sub in candidatos.items():
        erros = []
        for k, d in dados.items():
            if len(d) >= 6:
                e = erro_predicao(d, set(sub))
                if e:
                    erros.append(e)
        c1 = custo(dados, sub, 1) / 3600
        c3 = custo(dados, sub, 3) / 3600
        if erros:
            em = sum(x[0] for x in erros) / len(erros)
            ex = max(x[1] for x in erros)
            print(f"  {nome:<26} {em:>10.1f}% {ex:>9.1f}%   {c1:>7.2f} h    {c3:>7.2f} h")
        else:
            print(f"  {nome:<26} {'(referência)':>22}   {c1:>7.2f} h    {c3:>7.2f} h")

    print("\n" + "=" * 78)
    print("MÉTRICA CIENTÍFICA CORRETA: erro na estimativa do EXPOENTE k")
    print("=" * 78)
    print("  (o paper reporta o speedup em N=3.202 e a TENDÊNCIA; não interpola N=1.500)")
    print(f"\n  {'desenho':<26} {'erro médio em k':>16} {'erro máx':>10}")
    print("  " + "-" * 55)
    for nome, sub in candidatos.items():
        errs = []
        for k_, d in dados.items():
            if len(d) < 6:
                continue
            ns = sorted(d)
            f_all = ajusta(ns, [d[n] for n in ns], "potencia")
            tr = [n for n in ns if n in set(sub)]
            if len(tr) < 2 or not f_all:
                continue
            f_sub = ajusta(tr, [d[n] for n in tr], "potencia")
            if f_sub:
                errs.append(abs(f_sub[1][0] - f_all[1][0]) / abs(f_all[1][0]) * 100)
        if errs:
            print(f"  {nome:<26} {sum(errs)/len(errs):>15.1f}% {max(errs):>9.1f}%")

    print("\n" + "=" * 78)
    print("DISTRIBUIÇÃO DAS ESCALAS EM ESCALA LOG (onde a informação realmente está)")
    print("=" * 78)
    import math
    lo, hi = math.log10(100), math.log10(3202)
    print(f"\n  faixa coberta: {lo:.2f} a {hi:.2f} em log10 = {hi-lo:.2f} décadas\n")
    print("  escalas da v1 e sua posição relativa na faixa log:")
    for n in ESCALAS:
        pos = (math.log10(n) - lo) / (hi - lo)
        barra = "#" * int(pos * 40)
        print(f"    N={n:<5} {pos*100:5.1f}%  |{barra:<40}|")
    n_alto = sum(1 for n in ESCALAS if (math.log10(n) - lo) / (hi - lo) > 0.5)
    print(f"\n  {n_alto} das {len(ESCALAS)} escalas estão na METADE SUPERIOR da faixa log.")
    ideal = [round(10 ** (lo + i * (hi - lo) / 3)) for i in range(4)]
    print(f"  4 escalas log-equiespaçadas seriam: {ideal}")

    print("\n" + "=" * 78)
    print("TROCA: menos pontos -> mais repetições, pelo mesmo orçamento")
    print("=" * 78)
    orc = custo(dados, ESCALAS, 1) / 3600  # orçamento = o que a v1 gastou (8 pts, 1 rep)
    print(f"\n  Orçamento de referência (o que a v1 já gastou): {orc:.2f} h\n")
    print(f"  {'desenho':<26} {'reps possíveis no mesmo orçamento':>36}")
    print("  " + "-" * 64)
    for nome, sub in candidatos.items():
        c1 = custo(dados, sub, 1) / 3600
        if c1 > 0:
            print(f"  {nome:<26} {orc/c1:>32.1f} reps")


if __name__ == "__main__":
    main()
