# Genomic lakehouse benchmark on the 1000 Genomes exomes

Result files, scripts, and query text of the article "A genomic lakehouse for querying and updating a
clinical-scale exome cohort locally: benchmarking Parquet and DuckDB against joint VCF/BCF files and
bcftools on 3,202 exomes".

The study compared two ways of holding a cohort of exomes on one mini PC: one Parquet file per sample
queried in SQL with DuckDB, and one joint VCF.gz or BCF file queried with bcftools. The cohort was the
exome regions of the 3,202 samples of the 1000 Genomes Project reanalyzed with DRAGEN v4.4, at six cohort
sizes (100 to 3,202 samples). Outcomes were concordance of answers, query time, disk size, and the cost of
adding samples.

This repository holds what is needed to check every number and figure of the article. It does not hold the
genotype data, which are public (see "Data").

## Contents

- `dados_v3_previa/`: result files of the campaign (`v3_20261202`), copied unchanged from the machine that
  ran it. Despite the folder name, they are the final files.
  - `duckdb.csv`, `bcftools_raw.csv`: query times and answers, cold page cache, three repetitions.
  - `duckdb_quente.csv`, `bcftools_raw_quente.csv`: warm page cache at 3,202 samples.
  - `bcftools_raw_q5c2.csv`, `bcftools_raw_q5c_quente.csv`: Q5 with the bcftools command reported in the
    article (protocol Amendment 8). The values of the command first written are in `bcftools_raw.csv`.
  - `q5_diagnostico_N100.csv`, `q5_diagnostico_N3202.csv`: allele-by-allele comparison of the Q5 answers.
  - `*_rem_*.csv`: cells measured again because the host was loaded during the first measurement.
  - `equivalencia.csv`: answers of the two tools side by side.
  - `concordancia_conjuntos/`: item-by-item comparison of the full answers at 1,000 and 3,202 samples
    (allele sets of each allele query, per-sample values of Q6, Q9, and Q10), written by
    `codigo/extra/concordancia_conjuntos.py`.
  - `normalizado/`: bcftools times on joint files normalized once beforehand (eight queries, 1,000 and
    3,202 samples, three cold repetitions), written by `codigo/extra/medir_normalizado.py`.
  - `tamanho.csv`: bytes of each representation, with and without index files.
  - `ingestao.csv`, `ingestao_grande.csv`: incremental ingestion.
  - `qc_por_amostra.csv`: the four quality-control metrics of each sample.
  - `populations.tsv`, `superpop/`: population and superpopulation of each sample.
- `suplementar/`: the files cited in the article, in English.
  - `queries.md`: the SQL statement and the bcftools command of each of the eleven queries, extracted from
    the campaign code, with the awk and Python programs they call. `queries_check_N100.txt` is the output of
    running that text, as printed, on the 100-sample cohort: the 23 answers equal those recorded in the
    campaign.
    `queries.docx` is the same text in Word format, written by `codigo/converter_docx.py`.
  - `pathogenic_alleles_above_1pct.csv`: the eleven alleles of Figure S2C, with ClinVar titles, frequencies,
    and homozygote counts.
  - `vus_above_1pct.csv`: the 433 variants of uncertain significance with FAF95 above 1% in some
    superpopulation.
  - `indel_unreliable_intervals.csv`: the 2,863 capture intervals listed as unreliable for indels.
  - `thread_sweep.csv`: the thread sweep made before the measurements.
- `dados_suplementares/`: result files of the supplementary analyses, copied unchanged from the campaign,
  with Portuguese column names. The four CSV files of `suplementar/` are their English versions, written by
  `codigo/traduzir_arquivos.py`; the scripts read the originals.
- `codigo/`: scripts that produce the figures and the values quoted in the article.
  `codigo/extra/` holds the analyses run after the campaign, on the same files, without changing them.
- `figures/`: the six figures and `valores.json`, the file from which every number of the article is taken.
- `campanha_v3/`: the code that ran the campaign (`scripts/`, `tests/`), the launch scripts, and the study
  protocol with its amendments (`PROTOCOLO_v3.md`).

Folder names, code comments, the protocol, and the column names of the campaign files are in Portuguese.
The files of `suplementar/` and this file are in English.

## Reproducing the figures and values

Python 3.12 with matplotlib and numpy. From the root of the repository:

```
FIG_DADOS=dados_v3_previa FIG_DADOS_INGESTAO=dados_v3_previa FIG_SAIDA=figures FIG_CAMPANHA=v3_20261202 FIG_ESCALAS=100,250,500,1000,2000,3202 FIG_REPS_BCF=3 python codigo/figuras_artigo.py
python codigo/figura_suplementar_clinica.py
```

The first command writes Figures 1 to 4, Figure S1, and `figures/valores.json`; the second writes Figure S2.
Both read only the files of this repository.

`codigo/conferir_numeros.py` compares each number quoted in the manuscript with `valores.json` and the
supplementary files. It needs the manuscript text (`artigo_lakehouse_imrd.md`), which is not in the
repository.

## Running the queries

`suplementar/queries.md` gives each query as it ran, with placeholders for the paths. Running them needs the
per-sample Parquet files and the joint files (see "Rebuilding the data files"), DuckDB 1.5.3, and
bcftools 1.22. `codigo/gerar_suplemento_consultas.py` and
`codigo/conferir_suplemento_consultas.py` regenerate and check that file inside the campaign
environment.

## Rebuilding the data files

The per-sample VCF, joint, and Parquet files (about 47 GB) are not deposited: the DRAGEN reanalysis is
distributed without a declared license, so derived files are not redistributed here. They are rebuilt
from the public bucket in three steps:

1. Per-sample exome VCFs. Download the hard-filtered VCF of each of the 3,202 samples from the bucket and
   restrict it to the capture regions (BED file of the IDT xGen Exome Hyb Panel v2 padded by 50 bp, 188,329 intervals).
   `campanha_v3/recortar_exoma.sh` does it. The original step ran before the campaign and its script was not
   kept; this one was written afterwards from the bcftools command recorded in the header of the VCFs, and
   on one sample its records were identical to those of the file used in the campaign. The BED file is
   `campanha_v3/regioes/Chamada-IDT_Exome_v2-p50.bed`; `panel_cancer.bed`, in the same folder, holds the
   five regions of Q1, Q2, and Q11.
2. Joint files. `campanha_v3/scripts/preparar_v3.py` sets the stratified order of the samples (`ordem`),
   the folders (`layout`), and the joint VCF.gz and BCF of each cohort size (`joints`).
3. Parquet. `campanha_v3/scripts/conv_full2.py <sample.vcf.gz> <sample.parquet>` converts one sample,
   keeping the 24 INFO and 24 FORMAT fields.

The order of the samples at each cohort size is in `dados_v3_previa/superpop/` and `populations.tsv`.

## Data

- 1000 Genomes Project, DRAGEN v4.4 reanalysis: AWS Open Data registry, bucket `1000genomes-dragen-v4-4-7`.
- ClinVar: GRCh38 VCF from the NCBI FTP site, file date 29 November 2026.

## License and citation

The code (`campanha_v3/`, `codigo/`) is under the MIT License (`LICENSE`); the result files, figures, and
documentation are under CC BY 4.0 (`LICENSE-data.md`). An archived copy of this repository is in Zenodo
(https://doi.org/10.5281/zenodo.XXXXXXX). To cite it, see `CITATION.cff`.
