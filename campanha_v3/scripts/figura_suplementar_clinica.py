"""Figura suplementar de página inteira: perguntas clínicas respondidas na coorte do laboratório.

Mesmas convenções das figuras do artigo (codigo/figuras_artigo.py): paleta Okabe-Ito, DejaVu Sans
8 pt, sem borda superior e direita, 300 dpi, letras de painel em negrito, marca d'água de preview.

Lê apenas resultados/lab_*.csv, produzidos por scripts/perguntas_laboratorio.py.

Uso:  python scripts/figura_suplementar_clinica.py [--saida DIR] [--marca TEXTO]
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
COR = {"duckdb": "#0072B2", "vcfgz": "#D55E00", "bcf": "#E69F00", "persample": "#CC79A7",
       "v1": "#56B4E9", "verde": "#009E73", "cinza": "#6B6B6B", "linha": "#BBBBBB"}
COR_SP = {"AFR": "#0072B2", "AMR": "#D55E00", "EAS": "#009E73", "EUR": "#CC79A7", "SAS": "#E69F00"}
GRUPOS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
DPI = 300
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight", "savefig.dpi": DPI})


def letra(ax, s, x=-0.14, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11, weight="bold", va="bottom")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dados", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--saida", type=Path, default=RAIZ / "resultados")
    ap.add_argument("--marca", default="")
    a = ap.parse_args()

    def ler(nome):
        with open(a.dados / nome, newline="", encoding="utf-8") as f:
            return list(csv.DictReader(f))

    resumo = {r["metrica"]: r["valor"] for r in ler("lab_resumo.csv")}
    plp = ler("lab_plp_alelos.csv")
    q1 = ler("lab_q1_fila_revisao.csv")
    q2 = ler("lab_q2_vus.csv")
    tempos = ler("lab_tempos.csv")
    n_plp = len(plp)

    fig = plt.figure(figsize=(7.4, 9.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.45, 0.95], hspace=0.62, wspace=0.34)

    # ---------------- A: em quantos grupos de ancestralidade cada alelo P/LP aparece
    ax = fig.add_subplot(gs[0, 0])
    cont = [sum(1 for r in plp if int(r["n_grupos_com_o_alelo"]) == k) for k in range(1, 6)]
    bb = ax.bar(range(1, 6), cont, color=[COR["duckdb"]] + [COR["cinza"]] * 4, width=0.68)
    for b, v in zip(bb, cont):
        ax.text(b.get_x() + b.get_width() / 2, v + max(cont) * 0.03, f"{v:,}", ha="center", fontsize=7)
    ax.set_yscale("log")
    ax.set_ylim(1, max(cont) * 4)
    ax.set_xticks(range(1, 6))
    ax.set_xlabel("Ancestry groups carrying the allele")
    ax.set_ylabel("ClinVar P/LP alleles")
    ax.set_title(f"{100 * cont[0] / n_plp:.1f}% are seen in one group only", fontsize=8, loc="left")
    letra(ax, "A")

    # ---------------- B: frequência local x frequência global do ClinVar (AF_EXAC)
    ax = fig.add_subplot(gs[0, 1])
    com = [(float(r["af_exac"]), float(r["af_grupo"]), r["grupo_de_maior_af"]) for r in plp
           if r["af_exac"] and float(r["af_exac"]) > 0 and float(r["af_grupo"]) > 0]
    sem = sum(1 for r in plp if not r["af_exac"])
    for g in GRUPOS:
        xs = [x for x, y, s in com if s == g]
        ys = [y for x, y, s in com if s == g]
        ax.scatter(xs, ys, s=5, color=COR_SP[g], alpha=0.55, lw=0, label=g)
    lim = [1e-6, 1]
    ax.plot(lim, lim, color=COR["cinza"], lw=0.8, ls="--", zorder=0)
    acima = sum(1 for x, y, _ in com if y > x)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("Global frequency in ClinVar (AF_EXAC)")
    ax.set_ylabel("Frequency in the group that carries it")
    ax.set_title(f"{100 * acima / len(com):.0f}% above the diagonal;\n{sem:,} alleles have no global value",
                 fontsize=8, loc="left")
    ax.legend(frameon=False, fontsize=6.2, loc="lower right", handletextpad=0.3,
              borderpad=0.2, labelspacing=0.25, title="Group", title_fontsize=6.4)
    letra(ax, "B")

    # ---------------- C: fila de revisão, com FAF95 e Hardy-Weinberg
    ax = fig.add_subplot(gs[1, :])
    q1 = sorted(q1, key=lambda r: float(r["faf95_grupo"]))
    y = np.arange(len(q1))
    for i, r in enumerate(q1):
        g = r["grupo"]
        af, faf = float(r["af_grupo"]), float(r["faf95_grupo"])
        ax.plot([faf, af], [i, i], color=COR_SP[g], lw=2.2, solid_capstyle="round", zorder=2)
        ax.scatter([af], [i], s=34, color=COR_SP[g], zorder=3)
        if r["af_exac"] and float(r["af_exac"]) > 0:
            ax.scatter([float(r["af_exac"])], [i], s=30, facecolor="white",
                       edgecolor=COR["cinza"], lw=1.1, zorder=3)
            ax.plot([float(r["af_exac"]), faf], [i, i], color=COR["linha"], lw=0.7, ls=":", zorder=1)
    ax.axvline(0.01, color=COR["cinza"], lw=0.8, ls="--")
    ax.axvline(0.05, color=COR["cinza"], lw=0.8, ls="-.")
    ax.text(0.0105, len(q1) - 0.35, "BS1 (1%)", fontsize=6.4, color=COR["cinza"])
    ax.text(0.052, len(q1) - 0.35, "BA1 (5%)", fontsize=6.4, color=COR["cinza"])
    ax.set_yticks(y, [f"{r['gene']}  {r['grupo']}" for r in q1], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlim(5e-4, 0.3)
    ax.set_ylim(-0.8, len(q1) - 0.2)
    ax.set_xlabel("Allele frequency (filled: group; open: global AF_EXAC; bar: down to FAF95)")
    ax.set_title("Review worklist: ClinVar P/LP (2+ stars) above BS1 in some group", fontsize=8, loc="left")
    # coluna de Hardy-Weinberg à direita
    ax.text(1.013, 1.028, "hom.\nobs/exp", transform=ax.transAxes, fontsize=6.4,
            ha="left", va="bottom", color=COR["cinza"], linespacing=1.2)
    for i, r in enumerate(q1):
        oe = r["obs_sobre_esperado"]
        esp = float(r["homozigotos_esperados_hwe"])
        if oe:
            v = float(oe)
            cor = COR["verde"] if v >= 1.5 else (COR["vcfgz"] if v < 0.5 else "black")
            txt, peso = f"{int(r['homozigotos_observados'])}/{esp:.1f}", "bold" if (v >= 1.5 or v < 0.5) else "normal"
        else:
            cor, txt, peso = COR["linha"], f"{int(r['homozigotos_observados'])}/{esp:.1f}", "normal"
        ax.text(1.02, i, txt, transform=ax.get_yaxis_transform(), fontsize=6.6,
                va="center", color=cor, weight=peso)
    notas = [("TTR", "AFR"), ("HBB", "AFR")]
    for i, r in enumerate(q1):
        if (r["gene"], r["grupo"]) in notas and abs(float(r["af_grupo"]) - 0.0196) < 1e-4:
            ax.annotate("true founder variant:\nmust not be downgraded", xy=(float(r["af_grupo"]), i),
                        xytext=(0.075, i - 1.9), fontsize=6.4, color=COR["vcfgz"],
                        arrowprops=dict(arrowstyle="->", color=COR["vcfgz"], lw=0.8))
    letra(ax, "C", x=-0.155, y=1.03)

    # ---------------- D: VUS acima do limiar, por grupo
    ax = fig.add_subplot(gs[2, 0])
    so = {g: sum(1 for r in q2 if r["grupo"] == g and r["so_aparece_por_grupo"] == "sim") for g in GRUPOS}
    tot = {g: sum(1 for r in q2 if r["grupo"] == g) for g in GRUPOS}
    ax.bar(GRUPOS, [tot[g] - so[g] for g in GRUPOS], color=COR["linha"], width=0.66,
           label="also found cohort-wide")
    ax.bar(GRUPOS, [so[g] for g in GRUPOS], bottom=[tot[g] - so[g] for g in GRUPOS],
           color=[COR_SP[g] for g in GRUPOS], width=0.66, label="only found by group")
    for i, g in enumerate(GRUPOS):
        ax.text(i, tot[g] + 6, f"{tot[g]}", ha="center", fontsize=7)
    ax.set_ylabel("ClinVar VUS above BS1")
    ax.set_ylim(0, max(tot.values()) * 1.22)
    ax.set_title(f"{sum(so.values())} of {len(q2)} VUS need the group view", fontsize=8, loc="left")
    ax.legend(frameon=False, fontsize=6.3, loc="upper right", handlelength=1.1, borderpad=0.2)
    letra(ax, "D")

    # ---------------- E: tempo de cada consulta
    ax = fig.add_subplot(gs[2, 1])
    rot = {"tabela: portadores por alelo e amostra (autossomos)": "Build cohort table",
           "tabela: contagem alélica por grupo": "Allele counts by group",
           "Q1/Q2: juntar coorte com ClinVar": "Join cohort to ClinVar",
           "Q3: carga P/LP por amostra": "P/LP burden per sample",
           "Q4: cobertura do alvo": "Capture-target coverage"}
    nomes = [rot.get(r["consulta"], r["consulta"]) for r in tempos]
    vals = [float(r["segundos"]) for r in tempos]
    cores = [COR["cinza"] if "Build" in n or "Allele" in n else COR["duckdb"] for n in nomes]
    yy = np.arange(len(nomes))[::-1]
    ax.barh(yy, vals, color=cores, height=0.62)
    for y_, v in zip(yy, vals):
        ax.text(v * 1.18, y_, f"{v:.2f} s", va="center", fontsize=6.8)
    ax.set_yticks(yy, nomes, fontsize=6.8)
    ax.set_xscale("log")
    ax.set_xlim(0.2, max(vals) * 9)
    ax.set_xlabel("Time on the mini PC (s)")
    ax.set_title("Each clinical question, once the table exists", fontsize=8, loc="left")
    letra(ax, "E", x=-0.52)

    fig.text(0.5, 0.055,
             f"All values from the laboratory's own {int(resumo['alelos_plp_2estrelas_carregados']):,} "
             "ClinVar P/LP alleles (2+ stars) carried by the 3,202-sample cohort, autosomes only. "
             "Frequency alone does not reclassify:\nthe output is a worklist for a curator, and a true "
             "founder variant is common and still pathogenic.", ha="center", fontsize=6.6,
             color=COR["cinza"], linespacing=1.5)
    if a.marca:
        topo = max(ax_.get_position().y1 for ax_ in fig.axes)
        fig.text(0.5, topo + 0.03, a.marca, ha="center", va="bottom", fontsize=8,
                 color="#B00020", weight="bold")
    destino = a.saida / "Figure_S2_Clinical_Questions.png"
    fig.savefig(destino)
    plt.close(fig)
    print(f"gravada: {destino}")


if __name__ == "__main__":
    main()
