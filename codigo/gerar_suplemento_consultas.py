"""Supplementary File S1: the text of the eleven queries, taken from the campaign code.

Runs inside the campaign environment (WSL) and only reads it: imports scripts/pipeline_noite.py,
renders the SQL and the bcftools command of each query at N = 3,202 and replaces the paths of the
machine by placeholders. The SQL and the commands are never typed here; only the short description
of each query is. Nothing is written in the campaign folder.

Usage (from WSL):  bash ~/strobe_v3/gerar_s1.sh <this file> <output.md>
"""
import ast
import os
import re
import subprocess
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, os.environ["RAIZ"])
import duckdb  # noqa: E402
from scripts import pipeline_noite as P  # noqa: E402

SAIDA = Path(sys.argv[1])
N = 3202
SUPERPOP = ("AFR", "AMR", "EAS", "EUR", "SAS")
ORDEM = ["Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons", "Q6_per_sample",
         "Q7_pop_join", "Q8_high_vaf", "Q9_sex_check_x", "Q10_idr_baf", "Q11_pop_freq"]

# The lists of samples by superpopulation are files written by the campaign; here they are only
# named, so that this script writes nothing there.
P._listas_superpop = lambda ids=None: {sp: f"<samples_{sp}.txt>" for sp in SUPERPOP}

assert P.BCF_THREADS == 2 and P.THREADS == 16, (P.BCF_THREADS, P.THREADS)
assert P.ESCALAS == [100, 250, 500, 1000, 2000, 3202], P.ESCALAS

# ------------------------------------------------------------------ text written by hand
TEXTO = {
    "Q1_brca1": ("BRCA1 region", "Positional, one region",
                 "Which alternative alleles does the cohort carry in *BRCA1*?",
                 "Number of distinct alleles with at least one carrier in the region."),
    "Q2_panel": ("Five-gene panel", "Positional, five regions",
                 "Which alternative alleles does the cohort carry in the five genes of the panel "
                 "(*BRCA1*, *BRCA2*, *TP53*, *ATM*, and *CHEK2*)?",
                 "Number of distinct alleles with at least one carrier in the five regions."),
    "Q3_hom_alt": ("Homozygous alleles", "Cohort scan",
                   "Which alleles have at least one homozygous carrier?",
                   "Number of distinct alleles with at least one sample carrying two copies of the same "
                   "alternative allele (`1/1`, `2/2`). A haploid genotype (`1`) is not homozygous."),
    "Q4_carriers": ("Alleles with a carrier", "Cohort scan",
                    "How many distinct alternative alleles does the cohort carry?",
                    "Number of distinct alleles with at least one carrier."),
    "Q5_singletons": ("Singleton alleles", "Cohort scan with a count per allele",
                      "Which alleles are carried by exactly one sample?",
                      "Number of alleles with exactly one carrier."),
    "Q6_per_sample": ("Variants per sample", "Aggregation by sample",
                      "How many variants does each sample carry?",
                      "The query counts the non-reference genotypes of each sample; the value compared "
                      "is the number of samples in the answer, which must equal N."),
    "Q7_pop_join": ("Alleles by superpopulation", "Join with an external table",
                    "How are the alleles distributed among the five superpopulations?",
                    "Number of distinct pairs (allele, superpopulation) with at least one carrier. VCF has "
                    "no join, so bcftools makes one pass per superpopulation and the counts are added."),
    "Q8_high_vaf": ("Allele fraction above 0.9", "Quality control, arithmetic on a FORMAT field",
                    "Which alleles have a carrier with almost all reads supporting the allele?",
                    "Number of distinct alleles for which at least one carrier has "
                    "AD(allele) / (AD(reference) + AD(allele)) above 0.9."),
    "Q9_sex_check_x": ("chrX sex check", "Quality control, ratio per sample",
                       "Does the number of X chromosomes inferred from the genotypes match the registered sex?",
                       "The query computes, for each sample, the ratio of heterozygous to homozygous or "
                       "haploid genotypes on chrX; the value compared is the number of samples with a ratio "
                       "below 0.2."),
    "Q10_idr_baf": ("BAF interdecile range", "Quality control, percentiles per sample",
                    "Is the allele fraction of the heterozygous genotypes of a sample too dispersed, as in "
                    "contamination?",
                    "The query computes, for each sample, the interdecile range (90th minus 10th percentile) "
                    "of the allele fraction of its reference/alternative heterozygous genotypes with depth of "
                    "at least 10; the value compared is the sum over the samples of the range rounded to "
                    "three decimals and multiplied by 1,000, an integer that changes if any sample changes."),
    "Q11_pop_freq": ("Panel by superpopulation", "Positional and join",
                     "How are the alleles of the five-gene panel distributed among the superpopulations?",
                     "As Q7, restricted to the five regions of the panel."),
}


# ------------------------------------------------------------------ rendering
def limpar(s):
    """Replaces the paths of the machine by placeholders; the logic is not touched."""
    for de, para in ((f"{P.PY} {P.RAIZ}/scripts/q10_idr.py", "python q10_idr.py"),
                     (str(P.Q5_AWK), "q5_singletons.awk"),
                     (str(P.JOINT_VCF / f"N{N}.vcf.gz"), "<joint>"),
                     (str(P.JOINT_BCF / f"N{N}.bcf"), "<joint>"),
                     (str(P.PANEL_BED), "<panel.bed>"),
                     (str(P.REF_FA), "<reference.fa>"),
                     (str(P.POP), "<populations.tsv>")):
        s = s.replace(de, para)
    s = re.sub(r"\[(?:'[^'\]]*/SAMPLE_[ABC]\.parquet',?)+\]", "<parquet_files>", s)
    assert str(P.RAIZ) not in s and "/home/" not in s and "SAMPLE_" not in s, s[:300]
    return s


def formatar_sql(s):
    """One clause per line, indented by the depth of the parentheses. Only line breaks are added."""
    for kw in (" FROM ", " WHERE ", " GROUP BY ", " HAVING ", " JOIN ", " ORDER BY "):
        s = s.replace(kw, "\n" + kw.strip() + " ")
    linhas, prof = [], 0
    for linha in s.split("\n"):
        linhas.append("  " * prof + linha)
        prof += linha.count("(") - linha.count(")")
    assert prof == 0, prof
    return "\n".join(linhas)


def formatar_shell(c):
    """One stage per line."""
    if c.startswith("{ "):                       # Q7 and Q11: one pass per superpopulation
        dentro, fim = c[2:].rsplit(" } | ", 1)
        passes = [p.strip() for p in re.split(r";\s*(?=bcftools view|$)", dentro) if p.strip()]
        assert len(passes) == len(SUPERPOP), len(passes)
        corpo = ";\n  ".join(p.replace(" | ", " \\\n      | ") for p in passes)
        return "{ " + corpo + ";\n} | " + fim
    return c.replace(" | ", " \\\n  | ")


def comandos(q5_corrigida, backend):
    P.Q5_CORRIGIDA = q5_corrigida
    return {q: limpar(P.preparar_cmd_bcftools(c)) for q, c in P._cmds_bcftools(N, backend).items()}


ids = ["SAMPLE_A", "SAMPLE_B", "SAMPLE_C"]
SQL = {q: limpar(f(3)) for q, f in P._queries_duckdb(ids)}
CMD = comandos(True, "vcfgz")
CMD_ORIG = comandos(False, "vcfgz")
assert CMD == comandos(True, "bcf"), "the command of VCF.gz and BCF must differ only in the input file"
assert CMD_ORIG == comandos(False, "bcf")
assert {q for q in ORDEM if CMD[q] != CMD_ORIG[q]} == {"Q5_singletons"}
assert "norm --threads 2 -m +any" in CMD_ORIG["Q5_singletons"] and "+any" not in CMD["Q5_singletons"]


def sem_comentarios_awk(texto):
    return "\n".join(l for l in texto.splitlines() if not l.lstrip().startswith("#")).strip()


def sem_comentarios_python(texto):
    arvore = ast.parse(texto)
    for no in ast.walk(arvore):
        corpo = getattr(no, "body", None)
        if (isinstance(corpo, list) and corpo and isinstance(corpo[0], ast.Expr)
                and isinstance(getattr(corpo[0], "value", None), ast.Constant)
                and isinstance(corpo[0].value.value, str)):
            del corpo[0]
    return ast.unparse(arvore)


bcftools_v = subprocess.run(["bcftools", "--version"], capture_output=True, text=True).stdout.splitlines()[:2]
bed = P.PANEL_BED.read_text().strip()
ch, a, b = P.BRCA1

L = []
A = L.append
A("# Supplementary File S1. Text of the eleven queries")
A("")
A("This file gives, for each of the eleven queries of the benchmark, the SQL statement run by DuckDB on the "
  "per-sample Parquet files and the command run by bcftools on the joint file, as they were measured in the "
  f"campaign (`{os.environ['CAMPANHA']}`). The statements and commands were extracted from the campaign code "
  "(`scripts/pipeline_noite.py`) by `gerar_suplemento_consultas.py`, not transcribed; only line breaks were "
  "added and the paths of the machine were replaced by the placeholders below. They are shown for the largest "
  f"cohort ({N:,} samples); at the other sizes only the list of Parquet files and the joint file change.")
A("")
A("## 1. Placeholders and settings")
A("")
A("- `<parquet_files>`: list of the N per-sample Parquet files, as `['a.parquet','b.parquet',...]`.")
A("- `<joint>`: the joint file of the N samples, VCF.gz or BCF. The command is the same for the two formats.")
A("- `<reference.fa>`: the GRCh38 reference FASTA used for normalization (`hg38_alt_masked_graph_v2.fa`).")
A("- `<panel.bed>`: BED file of the five-gene panel (Section 2).")
A("- `<populations.tsv>`: tab-separated table with the columns `sample_id`, `population`, and "
  "`superpopulation` of the 1000 Genomes Project. In the SQL of Q7 and Q11 the delimiter given to "
  "`read_csv` is a tab character.")
A("- `<samples_AFR.txt>` to `<samples_SAS.txt>`: one list of sample names per superpopulation, restricted "
  "to the samples of the cohort size, written from the same table.")
A("")
A(f"DuckDB {duckdb.__version__} ran each statement in a new connection with:")
A("")
A("```sql")
A(f"SET memory_limit='{P.MEM}';")
A(f"SET threads={P.THREADS};")
A("SET temp_directory='<temporary directory>';")
A("SET preserve_insertion_order=false;")
A("```")
A("")
A(f"{bcftools_v[0]} ({bcftools_v[1].strip()}) ran each command as `bash -o pipefail -c '<command>'` under GNU "
  f"`time`. The option `--threads {P.BCF_THREADS}` was added to every `bcftools view` and `bcftools norm`; "
  "`bcftools query` does not accept it, so a `query` that opens the joint file reads instead from a "
  f"`bcftools view --threads {P.BCF_THREADS} -Ou` placed before it. The commands below are shown after this "
  "rewriting, as they ran.")
A("")
A("## 2. Rules shared by the queries")
A("")
A("**Unit of count.** Every query that counts alleles counts distinct (chromosome, position, reference, "
  "alternative allele) in the minimal representation. On the joint file, `bcftools norm -m -any -f` splits "
  "multiallelic records and left-aligns them against the reference. In SQL, each genotype is expanded into the "
  "alleles it carries, and the common trailing and then leading bases of the reference and the allele are "
  "removed, keeping at least one base (the nested subqueries shared by Q1 to Q5, Q7, Q8, and Q11). The queries that "
  "aggregate by sample (Q6, Q9, and Q10) read the records as stored and do not use the normalization.")
A("")
A("**Carrier.** A sample carries an allele when its genotype cites it; the genotype may be diploid, phased, or "
  "haploid (`0/1`, `1|0`, `1/2`, `1`). The predicates are:")
A("")
A("```")
A(f"SQL       {P.GT_NAOREF_SQL}")
A(f"awk       {P.GT_NAOREF_AWK}")
A('bcftools  GT="alt"')
A("```")
A("")
A("**Homozygous carrier (Q3).** Two copies of the same alternative allele:")
A("")
A("```")
A(f"SQL       {P.GT_HOMALT_SQL}")
A('bcftools  GT="AA"')
A("```")
A("")
A("**Regions (Q1, Q2, and Q11).** The five regions come from one BED file, read by bcftools with `-R`. "
  "BED coordinates are 0-based and half-open; the SQL predicates use the same regions converted to 1-based "
  f"inclusive positions, so that *BRCA1* is {ch}:{a:,}-{b:,}.")
A("")
A("```")
A(bed)
A("```")
A("")
A("**Count of alleles on the bcftools side.** After normalization the joint file can hold the same allele in "
  "two records, so the records are not counted with `wc -l`; the awk program at the end of the commands counts "
  "each (chromosome, position, reference, alternative allele) once.")
A("")
A("## 3. The queries")
A("")
for q in ORDEM:
    titulo, padrao, pergunta, valor = TEXTO[q]
    A(f"### {q.split('_')[0]}. {titulo}")
    A("")
    A(f"**Access pattern.** {padrao}.")
    A("")
    A(f"**Question.** {pergunta}")
    A("")
    A(f"**Value compared.** {valor}")
    A("")
    A("DuckDB on the per-sample Parquet files:")
    A("")
    A("```sql")
    A(formatar_sql(SQL[q]))
    A("```")
    A("")
    if q == "Q5_singletons":
        A("The statement counts rows (`HAVING COUNT(*)=1`), as measured. When one sample carries the allele in two "
          "records of its file, the allele has two rows and is not counted. The diagnosis made after the campaign "
          "counted the alleles carried by one sample (`HAVING MIN(filename) = MAX(filename)`), which gave the "
          "answer of the bcftools command below (Section 3.3 of the article).")
        A("")
        A("bcftools on the joint file, command reported in the article (protocol Amendment 8):")
    else:
        A("bcftools on the joint file:")
    A("")
    A("```bash")
    A(formatar_shell(CMD[q]))
    A("```")
    A("")
    if q == "Q5_singletons":
        A("bcftools on the joint file, command first written in the protocol and replaced after the campaign. "
          "It rejoined the records at the same position (`norm -m +any`), which turns a haploid genotype (`1`) into "
          "`1/.`, no longer counted as a carrier; its times are kept in the result files and are not those of the "
          "figures:")
        A("")
        A("```bash")
        A(formatar_shell(CMD_ORIG[q]))
        A("```")
        A("")
    if q == "Q10_idr_baf":
        A("VCF has no percentile function: the genotypes are written as text and the percentiles are computed by "
          "`q10_idr.py` (Section 4).")
        A("")

A("## 4. Programs called by the commands")
A("")
A("The comments of the two programs were removed; the code is unchanged.")
A("")
A("**`q5_singletons.awk` (Q5).** Reads one line per record, `CHROM:POS:REF:ALT<TAB>SAMPLE,SAMPLE,...`, sorted by "
  "position, gathers the carriers of each allele across the records of the same position, and prints the number "
  "of alleles with one carrier.")
A("")
A("```awk")
A(sem_comentarios_awk(P.Q5_AWK.read_text()))
A("```")
A("")
A("**`q10_idr.py` (Q10).** Reads one line per heterozygous genotype, `SAMPLE<TAB>allele fraction`, and prints "
  "the sum over the samples of the interdecile range rounded to three decimals and multiplied by 1,000.")
A("")
A("```python")
A(sem_comentarios_python((P.RAIZ / "scripts" / "q10_idr.py").read_text()))
A("```")
A("")
A(f"Generated on {date.today():%d %B %Y} from the code of campaign `{os.environ['CAMPANHA']}`.")

SAIDA.write_text("\n".join(L) + "\n", encoding="utf-8")
print(f"ok: {SAIDA} ({len(L)} lines)")
