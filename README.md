# Genomic lakehouse benchmark on the 1000 Genomes exomes

Result files, scripts, and query text of the article "A Genomic Lakehouse for Querying and Updating Local
Variant Databases of Clinical Laboratories".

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
  - `tamanho.csv`: bytes of each representation, with and without index files.
  - `ingestao.csv`, `ingestao_grande.csv`: incremental ingestion.
  - `qc_por_amostra.csv`: the four quality-control metrics of each sample.
  - `populations.tsv`, `superpop/`: population and superpopulation of each sample.
- `dados_suplementares/`: files of the supplementary analyses. Supplementary Data S1 is
  `lab_q1_fila_revisao.csv`, S2 is `lab_q2_vus.csv`, S3 is `pos_p4_regioes_indel_suspeitas.csv`, and S4 is
  `varredura_threads.csv`.
- `suplementar/Supplementary_File_S1_Queries.md`: the SQL statement and the bcftools command of each of the
  eleven queries, extracted from the campaign code. `conferencia_S1_N100.txt` is the output of running that
  text, as printed, on the 100-sample cohort: the 23 answers equal those recorded in the campaign.
- `codigo/`: scripts that produce the figures and the values quoted in the article.
- `figures/`: the six figures and `valores.json`, the file from which every number of the article is taken.
- `campanha_v3/`: the code that ran the campaign (`scripts/`, `tests/`), the launch scripts, and the study
  protocol with its amendments (`PROTOCOLO_v3.md`).

Column names, folder names, code comments, and the protocol are in Portuguese. Supplementary File S1 and
this file are in English.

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

Supplementary File S1 gives each query as it ran, with placeholders for the paths. Running them needs the
per-sample Parquet files and the joint files, which are built from the public data by
`campanha_v3/scripts/preparar_v3.py` (joint files) and `campanha_v3/scripts/conv_full2.py` (Parquet), and
DuckDB 1.5.3 and bcftools 1.22. `codigo/gerar_suplemento_consultas.py` and
`codigo/conferir_suplemento_consultas.py` regenerate and check the supplement inside the campaign
environment.

## Data

- 1000 Genomes Project, DRAGEN v4.4 reanalysis: AWS Open Data registry, bucket `1000genomes-dragen-v4-4-7`.
- ClinVar: GRCh38 VCF from the NCBI FTP site, file date 29 November 2026.

## License and citation

To be completed by the authors before the repository is made public: license of the code and of the result
files, and how to cite the article.
