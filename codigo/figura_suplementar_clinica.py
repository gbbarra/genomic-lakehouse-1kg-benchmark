"""Full-page supplementary figure: clinical questions answered on the laboratory's own cohort.

Same conventions as the manuscript figures (codigo/figuras_artigo.py): Okabe-Ito palette,
DejaVu Sans 8 pt, no top/right spines, 300 dpi, bold panel letters, preview watermark.

Reads only dados_suplementares/lab_*.csv, written by the campaign's
scripts/perguntas_laboratorio.py. No other project's data is involved.

Usage:  python -I codigo/figura_suplementar_clinica.py [--marca TEXTO]
"""
from __future__ import annotations

import argparse
import csv
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RAIZ = Path(__file__).resolve().parent.parent
COR = {"duckdb": "#0072B2", "vcfgz": "#D55E00", "bcf": "#E69F00", "persample": "#CC79A7",
       "v1": "#56B4E9", "verde": "#009E73", "cinza": "#6B6B6B", "linha": "#BBBBBB"}
COR_SP = {"AFR": "#0072B2", "AMR": "#D55E00", "EAS": "#009E73", "EUR": "#CC79A7", "SAS": "#E69F00"}
GRUPOS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
AC_MINIMO = 5          # above the 1/AN detection floor, so the local/global ratio is not an artefact
DPI = 300
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight", "savefig.dpi": DPI})


def letra(ax, s, x=-0.14, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11, weight="bold", va="bottom")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dados", type=Path, default=RAIZ / "dados_suplementares")
    ap.add_argument("--saida", type=Path, default=RAIZ / "figures")
    ap.add_argument("--marca", default="")
    a = ap.parse_args()
    a.saida.mkdir(exist_ok=True)

    def ler(nome):
        with open(a.dados / nome, newline="", encoding="utf-8") as f:
            return list(csv.DictReader(f))

    resumo = {r["metrica"]: r["valor"] for r in ler("lab_resumo.csv")}
    plp, q1, q2, tempos = ler("lab_plp_alelos.csv"), ler("lab_q1_fila_revisao.csv"), \
        ler("lab_q2_vus.csv"), ler("lab_tempos.csv")
    n_plp = len(plp)

    fig = plt.figure(figsize=(7.4, 10.2))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.95, 1.55, 0.9], hspace=0.46, wspace=0.42,
                          top=0.945, bottom=0.115, left=0.12, right=0.9)

    # ---------------- A: in how many ancestry groups each P/LP allele is seen
    ax = fig.add_subplot(gs[0, 0])
    cont = [sum(1 for r in plp if int(r["n_grupos_com_o_alelo"]) == k) for k in range(1, 6)]
    bb = ax.bar(range(1, 6), cont, color=[COR["duckdb"]] + [COR["cinza"]] * 4, width=0.66)
    for b, v in zip(bb, cont):
        ax.text(b.get_x() + b.get_width() / 2, v * 1.25, f"{v:,}", ha="center", fontsize=6.8)
    ax.set_yscale("log")
    ax.set_ylim(1, max(cont) * 6)
    ax.set_xticks(range(1, 6))
    ax.set_xlabel("Ancestry groups carrying it")
    ax.set_ylabel("ClinVar P/LP alleles")
    ax.set_title(f"{100 * cont[0] / n_plp:.1f}% in one group only", fontsize=8, loc="left", pad=16)
    letra(ax, "A", y=1.11)

    # ---------------- B: local frequency against the global value inside ClinVar
    ax = fig.add_subplot(gs[0, 1])
    com = [(float(r["af_exac"]), float(r["af_grupo"]), r["grupo_de_maior_af"], int(r["ac_grupo"]))
           for r in plp if r["af_exac"] and float(r["af_exac"]) > 0 and float(r["af_grupo"]) > 0]
    sem = sum(1 for r in plp if not r["af_exac"])
    for g in GRUPOS:
        pts = [(x, y) for x, y, s, _ in com if s == g]
        if pts:
            ax.scatter(*zip(*pts), s=4, color=COR_SP[g], alpha=0.5, lw=0, label=g)
    firmes = [(x, y) for x, y, _, ac in com if ac >= AC_MINIMO]
    razao = statistics.median(y / x for x, y in firmes)
    lim = (1e-6, 1.0)
    ax.plot(lim, lim, color=COR["cinza"], lw=0.8, ls="--", zorder=0)
    ax.axhline(1 / 1786, color=COR["vcfgz"], lw=0.8, ls=":", zorder=0)
    ax.text(0.95, 1 / 1786 / 1.7, "detection floor (1 allele)", fontsize=5.8,
            color=COR["vcfgz"], ha="right", va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("Global frequency (ClinVar AF_EXAC)")
    ax.set_ylabel("Frequency in its group")
    ax.set_title(f"median {razao:.0f}$\\times$ the global value\n({sem:,} more have no global value at all)",
                 fontsize=8, loc="left", pad=8)
    ax.legend(frameon=False, fontsize=6, loc="lower right", handletextpad=0.2,
              borderpad=0.15, labelspacing=0.2, markerscale=1.6)
    letra(ax, "B", y=1.11)

    # ---------------- C: the review worklist, with FAF95 and Hardy-Weinberg
    ax = fig.add_subplot(gs[1, :])
    q1 = sorted(q1, key=lambda r: float(r["faf95_grupo"]))
    for i, r in enumerate(q1):
        g, af, faf = r["grupo"], float(r["af_grupo"]), float(r["faf95_grupo"])
        ax.plot([faf, af], [i, i], color=COR_SP[g], lw=2.4, solid_capstyle="round", zorder=2)
        ax.scatter([af], [i], s=36, color=COR_SP[g], zorder=3)
        if r["af_exac"] and float(r["af_exac"]) > 0:
            ax.plot([float(r["af_exac"]), faf], [i, i], color=COR["linha"], lw=0.7, ls=":", zorder=1)
            ax.scatter([float(r["af_exac"])], [i], s=30, facecolor="white",
                       edgecolor=COR["cinza"], lw=1.1, zorder=3)
    ax.axvline(0.01, color=COR["cinza"], lw=0.9, ls="--")
    ax.axvline(0.05, color=COR["cinza"], lw=0.9, ls="-.")
    ax.text(0.0106, -0.72, "BS1 (1%)", fontsize=6.4, color=COR["cinza"])
    ax.text(0.053, -0.72, "BA1 (5%)", fontsize=6.4, color=COR["cinza"])
    # nome de cada alelo: título oficial do ClinVar buscado por coordenada (lab_q1_rotulos.csv)
    rotulo = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r["rotulo"] for r in ler("lab_q1_rotulos.csv")}
    ax.set_yticks(range(len(q1)),
                  [f"{rotulo[(r['chrom'], r['pos'], r['ref'], r['alt'])]}   {r['grupo']}" for r in q1],
                  fontsize=6.9)
    ax.set_xscale("log")
    ax.set_xlim(6e-4, 0.42)
    ax.set_ylim(-1.1, len(q1) - 0.3)
    ax.set_xlabel("Allele frequency — filled: in its group;  open: global AF_EXAC;  bar: down to FAF95")
    sub = "all eleven are established population-specific pathogenic alleles"
    ax.set_title("ClinVar P/LP alleles (2+ stars) with FAF95 above 1% in one ancestry group:\n" + sub,
                 fontsize=8, loc="left", pad=8, linespacing=1.6, x=-0.22)
    caixa_c = ax.get_position()   # abre margem à esquerda para os nomes das variantes
    ax.set_position([caixa_c.x0 + 0.135, caixa_c.y0, caixa_c.width - 0.135, caixa_c.height])
    ax.text(1.012, 1.015, "homozygotes\nobs / exp", transform=ax.transAxes, fontsize=6.2,
            ha="left", va="bottom", color=COR["cinza"], linespacing=1.25)
    for i, r in enumerate(q1):
        oe, esp = r["obs_sobre_esperado"], float(r["homozigotos_esperados_hwe"])
        txt = f"{int(r['homozigotos_observados'])} / {esp:.1f}"
        if oe and float(oe) >= 1.5:
            cor, peso = COR["verde"], "bold"
        elif oe and float(oe) < 0.5:
            cor, peso = COR["vcfgz"], "bold"
        elif oe:
            cor, peso = "black", "normal"
        else:
            cor, peso = COR["linha"], "normal"
        ax.text(1.02, i, txt, transform=ax.get_yaxis_transform(), fontsize=6.6,
                va="center", color=cor, weight=peso)
    letra(ax, "C", x=-0.345, y=1.05)

    # ---------------- D: VUS above the threshold, by group
    ax = fig.add_subplot(gs[2, 0])
    so = {g: sum(1 for r in q2 if r["grupo"] == g and r["so_aparece_por_grupo"] == "sim") for g in GRUPOS}
    tot = {g: sum(1 for r in q2 if r["grupo"] == g) for g in GRUPOS}
    ax.bar(GRUPOS, [tot[g] - so[g] for g in GRUPOS], color=COR["linha"], width=0.64)
    ax.bar(GRUPOS, [so[g] for g in GRUPOS], bottom=[tot[g] - so[g] for g in GRUPOS],
           color=[COR_SP[g] for g in GRUPOS], width=0.64)
    for i, g in enumerate(GRUPOS):
        ax.text(i, tot[g] + 9, f"{tot[g]}", ha="center", fontsize=6.8)
    ax.set_ylabel("ClinVar VUS above BS1")
    ax.set_ylim(0, max(tot.values()) * 1.3)
    ax.set_title(f"{sum(so.values())} of {len(q2)} need the group view", fontsize=8, loc="left", pad=16)
    ax.bar(0, 0, color=COR["linha"], label="also reached cohort-wide")
    ax.bar(0, 0, color=COR["duckdb"], label="threshold reached only by group")
    ax.legend(frameon=False, fontsize=6.2, loc="upper center", ncol=1, handlelength=1.0,
              borderpad=0.15, labelspacing=0.25, bbox_to_anchor=(0.62, 1.0))
    letra(ax, "D", y=1.11)

    # ---------------- E: how long each step took
    ax = fig.add_subplot(gs[2, 1])
    rot = {"tabela: portadores por alelo e amostra (autossomos)": "Cohort table",
           "tabela: contagem alélica por grupo": "Counts by group",
           "Q1/Q2: juntar coorte com ClinVar": "Join to ClinVar",
           "Q3: carga P/LP por amostra": "Burden per sample",
           "Q4: cobertura do alvo": "Target coverage"}
    nomes = [rot.get(r["consulta"], r["consulta"]) for r in tempos]
    vals = [float(r["segundos"]) for r in tempos]
    cores = [COR["cinza"] if n in ("Cohort table", "Counts by group") else COR["duckdb"] for n in nomes]
    yy = np.arange(len(nomes))[::-1]
    ax.barh(yy, vals, color=cores, height=0.6)
    for y_, v in zip(yy, vals):
        ax.text(v * 1.2, y_, f"{v:.1f} s", va="center", fontsize=6.6)
    ax.set_yticks(yy, nomes, fontsize=6.8)
    ax.set_xscale("log")
    ax.set_xlim(0.3, max(vals) * 14)
    ax.set_xlabel("Time on the mini PC (s)")
    ax.set_title("Grey: build once.  Blue: each question", fontsize=8, loc="left", pad=16)
    letra(ax, "E", x=-0.42, y=1.11)

    fig.text(0.5, 0.012,
             f"All values come from the {int(resumo['alelos_plp_2estrelas_carregados']):,} ClinVar P/LP "
             "alleles (2+ stars) that the 3,202-sample cohort carries, autosomes only. The eleven "
             "alleles in C are\nestablished pathogenic alleles that are common in the group shown, "
             "so frequency alone does not reclassify a variant. The median "
             f"{razao:.0f}-fold ratio in B is\nmeasured on the {len(firmes)} alleles seen at least "
             f"{AC_MINIMO} times, which sit above the detection floor.",
             ha="center", va="bottom", fontsize=6.5, color=COR["cinza"], linespacing=1.6)
    if a.marca:
        fig.text(0.5, 0.982, a.marca, ha="center", va="bottom", fontsize=8,
                 color="#B00020", weight="bold")
    destino = a.saida / "Figure_S2_Clinical_Questions.png"
    fig.savefig(destino)
    plt.close(fig)
    print(f"gravada: {destino}")
    print(f"  A: {cont[0]:,}/{n_plp:,} em um grupo só ({100 * cont[0] / n_plp:.1f}%)")
    print(f"  B: {len(com):,} com AF_EXAC, {sem:,} sem; mediana {razao:.1f}x entre os {len(firmes)} com AC>={AC_MINIMO}")
    print(f"  C: {len(q1)} variantes na fila   D: {sum(so.values())}/{len(q2)} VUS   E: {len(tempos)} etapas")


if __name__ == "__main__":
    main()
