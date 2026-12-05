"""ClinVar GRCh38 (VCF oficial do NCBI) -> Parquet, na mesma representação mínima da campanha.

Fonte primária: ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz, baixado por
~/strobe_v3/baixar_clinvar.sh. Nada vem de outro projeto.

Duas conversões necessárias para casar com os nossos dados:
  - o ClinVar nomeia os cromossomos sem o prefixo `chr`, a nossa referência usa `chr`;
  - cada (POS, REF, ALT) passa pela mesma representação mínima usada nas queries do benchmark,
    senão indel idêntico escrito com âncora diferente não casaria.

Guarda também AF_EXAC e AF_ESP, que são as frequências globais do PRÓPRIO arquivo do ClinVar e
servem de comparador independente da nossa coorte — ao contrário de AF_TGP, que é o 1000 Genomes
e seria circular aqui.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))
from scripts.v3_util import sql_alelo_minimo  # noqa: E402

CAMPOS = ("CHROM", "POS", "REF", "ALT", "CLNSIG", "CLNREVSTAT", "GENEINFO",
          "CLNHGVS", "MC", "AF_EXAC", "AF_ESP", "AF_TGP", "CLNDN")
FMT = ("%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/CLNSIG\\t%INFO/CLNREVSTAT\\t%INFO/GENEINFO\\t"
       "%INFO/CLNHGVS\\t%INFO/MC\\t%INFO/AF_EXAC\\t%INFO/AF_ESP\\t%INFO/AF_TGP\\t%INFO/CLNDN\\n")
# o esquema de estrelas do ClinVar, escrito por extenso para não depender de memória
ESTRELAS = """CASE revstat
    WHEN 'practice_guideline' THEN 4
    WHEN 'reviewed_by_expert_panel' THEN 3
    WHEN 'criteria_provided,_multiple_submitters,_no_conflicts' THEN 2
    WHEN 'criteria_provided,_single_submitter' THEN 1
    WHEN 'criteria_provided,_conflicting_classifications' THEN 1
    ELSE 0 END"""


def main() -> None:
    import duckdb

    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", type=Path, default=Path.home() / "strobe_v3" / "dados_clinvar" / "clinvar.vcf.gz")
    ap.add_argument("--saida", type=Path, default=Path.home() / "strobe_v3" / "dados_clinvar" / "clinvar.parquet")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    tsv = a.saida.with_suffix(".tsv")
    print(f"extraindo campos de {a.vcf.name} com bcftools...")
    with open(tsv, "w") as f:
        r = subprocess.run(["bcftools", "query", "-f", FMT.replace("\\\\", "\\"), str(a.vcf)],
                           stdout=f, stderr=subprocess.PIPE, text=True)
    assert r.returncode == 0, r.stderr[-2000:]

    con = duckdb.connect()
    con.execute(f"SET threads = {a.threads}")
    cols = ", ".join(f"'{c}':'VARCHAR'" for c in CAMPOS)
    bruto = (
        f"SELECT 'chr' || CHROM AS CHROM, CAST(POS AS BIGINT) AS POS, REF, ALT AS alelo, "
        f"CLNSIG, CLNREVSTAT, GENEINFO, CLNHGVS, MC, "
        f"TRY_CAST(AF_EXAC AS DOUBLE) AS af_exac, TRY_CAST(AF_ESP AS DOUBLE) AS af_esp, "
        f"TRY_CAST(AF_TGP AS DOUBLE) AS af_tgp, CLNDN "
        f"FROM read_csv('{tsv}', delim='\t', header=false, quote='', "
        f"columns={{{cols}}}, nullstr='.') "
        f"WHERE ALT <> '.' AND ALT NOT LIKE '%,%' AND REF <> '.'"
    )
    extras = ["CLNSIG", "CLNREVSTAT", "GENEINFO", "CLNHGVS", "MC", "af_exac", "af_esp", "af_tgp", "CLNDN"]
    con.execute(f"""COPY (
        SELECT CHROM AS chrom, POS AS pos, REF AS ref, alelo AS alt,
               CLNSIG AS classificacao, CLNREVSTAT AS revstat, {ESTRELAS} AS estrelas,
               GENEINFO AS gene_info, CLNHGVS AS hgvs, MC AS consequencia,
               af_exac, af_esp, af_tgp, CLNDN AS doenca
        FROM ({sql_alelo_minimo(bruto, extras)})
    ) TO '{a.saida}' (FORMAT parquet, COMPRESSION zstd)""")
    tsv.unlink()

    n = con.execute(f"SELECT COUNT(*) FROM read_parquet('{a.saida}')").fetchone()[0]
    print(f"{n:,} registros em {a.saida}")
    for cl, k in con.execute(f"""SELECT classificacao, COUNT(*) FROM read_parquet('{a.saida}')
        GROUP BY 1 ORDER BY 2 DESC LIMIT 8""").fetchall():
        print(f"  {k:>9,}  {cl}")
    print("  estrelas:", con.execute(
        f"SELECT estrelas, COUNT(*) FROM read_parquet('{a.saida}') GROUP BY 1 ORDER BY 1").fetchall())


if __name__ == "__main__":
    main()
