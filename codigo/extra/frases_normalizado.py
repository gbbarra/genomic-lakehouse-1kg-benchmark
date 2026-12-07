"""Values quoted in Section 3.2 for bcftools on joint files normalized beforehand.

Reads dados_v3_previa/normalizado/tempo_normalizado.csv (medir_normalizado.py) and figures/valores.json.
Imported by conferir_numeros.py; run alone, it prints the phrases.
"""
import csv
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent.parent
VARRE = ("Q3_hom_alt", "Q4_carriers", "Q5_singletons", "Q7_pop_join", "Q8_high_vaf")
POSIC = ("Q1_brca1", "Q2_panel", "Q11_pop_freq")


def frases(n="3202"):
    L = json.loads((RAIZ / "figures" / "valores.json").read_text(encoding="utf-8"))["latencia"]
    tempos = defaultdict(list)
    with open(RAIZ / "dados_v3_previa" / "normalizado" / "tempo_normalizado.csv") as f:
        for r in csv.DictReader(f):
            if r["N"] == n and r["rc"] == "0":
                tempos[(r["backend"], r["query"])].append(float(r["wall_s"]))
    med = {k: st.median(v) for k, v in tempos.items()}
    reps = {k: len(v) for k, v in tempos.items()}

    def campo(q, b):
        return L[q][b]["t"][n]

    def duck(q):
        return L[q]["bcf"]["t"][n] / L[q]["speedup_bcf"][n]

    bmin = min(med["bcf", q] for q in VARRE) / 60
    bmax = max(med["bcf", q] for q in VARRE) / 60
    vmin = min(med["vcfgz", q] for q in VARRE) / 60
    vmax = max(med["vcfgz", q] for q in VARRE) / 60
    rb = [campo(q, "bcf") / med["bcf", q] for q in VARRE]
    rv = [campo(q, "vcfgz") / med["vcfgz", q] for q in VARRE]
    dd = [med["bcf", q] / duck(q) for q in VARRE]
    pmax = max(med[b, q] for q in POSIC for b in ("bcf", "vcfgz"))
    return {
        "reps": reps,
        "f1": f"took {bmin:.1f} to {bmax:.1f} min on the normalized BCF, "
              f"{min(rb):.1f} to {max(rb):.1f} times less than with normalization in the command",
        "f2": f"and {vmin:.1f} to {vmax:.1f} min on the normalized VCF.gz ({min(rv):.1f} to {max(rv):.1f} times less)",
        "f3": f"DuckDB remained {round(min(dd))} to {round(max(dd))} times faster than the normalized BCF",
        "f4": f"took at most {pmax:.1f} s either way",
    }


if __name__ == "__main__":
    for k, v in frases().items():
        print(k, v)
