# Supplementary File S1. Text of the eleven queries

This file gives, for each of the eleven queries of the benchmark, the SQL statement run by DuckDB on the per-sample Parquet files and the command run by bcftools on the joint file, as they were measured in the campaign (`v3_20261202`). The statements and commands were extracted from the campaign code (`scripts/pipeline_noite.py`) by `gerar_suplemento_consultas.py`, not transcribed; only line breaks were added and the paths of the machine were replaced by the placeholders below. They are shown for the largest cohort (3,202 samples); at the other sizes only the list of Parquet files and the joint file change.

## 1. Placeholders and settings

- `<parquet_files>`: list of the N per-sample Parquet files, as `['a.parquet','b.parquet',...]`.
- `<joint>`: the joint file of the N samples, VCF.gz or BCF. The command is the same for the two formats.
- `<reference.fa>`: the GRCh38 reference FASTA used for normalization (`hg38_alt_masked_graph_v2.fa`).
- `<panel.bed>`: BED file of the five-gene panel (Section 2).
- `<populations.tsv>`: tab-separated table with the columns `sample_id`, `population`, and `superpopulation` of the 1000 Genomes Project. In the SQL of Q7 and Q11 the delimiter given to `read_csv` is a tab character.
- `<samples_AFR.txt>` to `<samples_SAS.txt>`: one list of sample names per superpopulation, restricted to the samples of the cohort size, written from the same table.

DuckDB 1.5.3 ran each statement in a new connection with:

```sql
SET memory_limit='4GB';
SET threads=16;
SET temp_directory='<temporary directory>';
SET preserve_insertion_order=false;
```

bcftools 1.22 (Using htslib 1.22.1) ran each command as `bash -o pipefail -c '<command>'` under GNU `time`. The option `--threads 2` was added to every `bcftools view` and `bcftools norm`; `bcftools query` does not accept it, so a `query` that opens the joint file reads instead from a `bcftools view --threads 2 -Ou` placed before it. The commands below are shown after this rewriting, as they ran.

## 2. Rules shared by the queries

**Unit of count.** Every query that counts alleles counts distinct (chromosome, position, reference, alternative allele) in the minimal representation. On the joint file, `bcftools norm -m -any -f` splits multiallelic records and left-aligns them against the reference. In SQL, each genotype is expanded into the alleles it carries, and the common trailing and then leading bases of the reference and the allele are removed, keeping at least one base (the nested subqueries shared by Q1 to Q5, Q7, Q8, and Q11). The queries that aggregate by sample (Q6, Q9, and Q10) read the records as stored and do not use the normalization.

**Carrier.** A sample carries an allele when its genotype cites it; the genotype may be diploid, phased, or haploid (`0/1`, `1|0`, `1/2`, `1`). The predicates are:

```
SQL       regexp_matches(GT, '(^|[/|])[1-9]')
awk       $2 ~ /(^|[\/|])[1-9]/
bcftools  GT="alt"
```

**Homozygous carrier (Q3).** Two copies of the same alternative allele:

```
SQL       split_part(replace(GT,'|','/'),'/',1) = split_part(replace(GT,'|','/'),'/',2) AND split_part(replace(GT,'|','/'),'/',1) NOT IN ('0','.') AND (GT LIKE '%/%' OR GT LIKE '%|%')
bcftools  GT="AA"
```

**Regions (Q1, Q2, and Q11).** The five regions come from one BED file, read by bcftools with `-R`. BED coordinates are 0-based and half-open; the SQL predicates use the same regions converted to 1-based inclusive positions, so that *BRCA1* is chr17:43,044,296-43,125,483.

```
chr17	43044295	43125483	BRCA1
chr13	32315474	32400266	BRCA2
chr17	7661779	7687550	TP53
chr11	108222484	108369102	ATM
chr22	28687820	28741601	CHEK2
```

**Count of alleles on the bcftools side.** After normalization the joint file can hold the same allele in two records, so the records are not counted with `wc -l`; the awk program at the end of the commands counts each (chromosome, position, reference, alternative allele) once.

## 3. The queries

### Q1. BRCA1 region

**Access pattern.** Positional, one region.

**Question.** Which alternative alleles does the cohort carry in *BRCA1*?

**Value compared.** Number of distinct alleles with at least one carrier in the region.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo))
FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
  FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
    FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
      FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
        FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
          FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
            FROM read_parquet(<parquet_files>, filename=true)
            WHERE true AND ((CHROM='chr17' AND POS BETWEEN 43044296 AND 43125483)))
          WHERE idx <= len(string_split(ALT, ',')))))))
```

bcftools on the joint file:

```bash
bcftools view --threads 2 -r chr17:43044296-43125483 <joint> -Ou 2>/dev/null \
  | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
  | bcftools view --threads 2 -H \
  | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'
```

### Q2. Five-gene panel

**Access pattern.** Positional, five regions.

**Question.** Which alternative alleles does the cohort carry in the five genes of the panel (*BRCA1*, *BRCA2*, *TP53*, *ATM*, and *CHEK2*)?

**Value compared.** Number of distinct alleles with at least one carrier in the five regions.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo))
FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
  FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
    FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
      FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
        FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
          FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
            FROM read_parquet(<parquet_files>, filename=true)
            WHERE true AND ((CHROM='chr17' AND POS BETWEEN 43044296 AND 43125483) OR (CHROM='chr13' AND POS BETWEEN 32315475 AND 32400266) OR (CHROM='chr17' AND POS BETWEEN 7661780 AND 7687550) OR (CHROM='chr11' AND POS BETWEEN 108222485 AND 108369102) OR (CHROM='chr22' AND POS BETWEEN 28687821 AND 28741601)))
          WHERE idx <= len(string_split(ALT, ',')))))))
```

bcftools on the joint file:

```bash
bcftools view --threads 2 -R <panel.bed> <joint> -Ou 2>/dev/null \
  | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
  | bcftools view --threads 2 -H \
  | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'
```

### Q3. Homozygous alleles

**Access pattern.** Cohort scan.

**Question.** Which alleles have at least one homozygous carrier?

**Value compared.** Number of distinct alleles with at least one sample carrying two copies of the same alternative allele (`1/1`, `2/2`). A haploid genotype (`1`) is not homozygous.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo))
FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
  FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
    FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
      FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
        FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
          FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
            FROM read_parquet(<parquet_files>, filename=true)
            WHERE true AND (split_part(replace(GT,'|','/'),'/',1) = split_part(replace(GT,'|','/'),'/',2) AND split_part(replace(GT,'|','/'),'/',1) NOT IN ('0','.') AND (GT LIKE '%/%' OR GT LIKE '%|%')))
          WHERE idx <= len(string_split(ALT, ',')))))))
```

bcftools on the joint file:

```bash
bcftools norm --threads 2 -m -any -f <reference.fa> <joint> -Ou 2>/dev/null \
  | bcftools view --threads 2 -H -G -i 'N_PASS(GT="AA")>=1' \
  | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'
```

### Q4. Alleles with a carrier

**Access pattern.** Cohort scan.

**Question.** How many distinct alternative alleles does the cohort carry?

**Value compared.** Number of distinct alleles with at least one carrier.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo))
FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
  FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
    FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
      FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
        FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
          FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
            FROM read_parquet(<parquet_files>, filename=true)
            WHERE true)
          WHERE idx <= len(string_split(ALT, ',')))))))
```

bcftools on the joint file:

```bash
bcftools norm --threads 2 -m -any -f <reference.fa> <joint> -Ou 2>/dev/null \
  | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
  | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'
```

### Q5. Singleton alleles

**Access pattern.** Cohort scan with a count per allele.

**Question.** Which alleles are carried by exactly one sample?

**Value compared.** Number of alleles with exactly one carrier.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(*)
FROM (SELECT CHROM,POS,REF,alelo
  FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
    FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
      FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
        FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
          FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
            FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
              FROM read_parquet(<parquet_files>, filename=true)
              WHERE true)
            WHERE idx <= len(string_split(ALT, ',')))))))
  GROUP BY 1,2,3,4
  HAVING COUNT(*)=1)
```

The statement counts rows (`HAVING COUNT(*)=1`), as measured. When one sample carries the allele in two records of its file, the allele has two rows and is not counted. The diagnosis made after the campaign counted the alleles carried by one sample (`HAVING MIN(filename) = MAX(filename)`), which gave the answer of the bcftools command below (Section 3.3 of the article).

bcftools on the joint file, command reported in the article (protocol Amendment 8):

```bash
bcftools norm --threads 2 -m -any -f <reference.fa> <joint> -Ou 2>/dev/null \
  | bcftools query -i 'GT="alt"' -f '%CHROM:%POS:%REF:%ALT\t[%SAMPLE,]\n' \
  | LC_ALL=C awk -f q5_singletons.awk
```

bcftools on the joint file, command first written in the protocol and replaced after the campaign. It rejoined the records at the same position (`norm -m +any`), which turns a haploid genotype (`1`) into `1/.`, no longer counted as a carrier; its times are kept in the result files and are not those of the figures:

```bash
bcftools norm --threads 2 -m -any -f <reference.fa> <joint> -Ou 2>/dev/null \
  | bcftools norm --threads 2 -m +any -Ou 2>/dev/null \
  | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
  | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")=1' \
  | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'
```

### Q6. Variants per sample

**Access pattern.** Aggregation by sample.

**Question.** How many variants does each sample carry?

**Value compared.** The query counts the non-reference genotypes of each sample; the value compared is the number of samples in the answer, which must equal N.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(*)
FROM (SELECT filename, COUNT(*) m
  FROM read_parquet(<parquet_files>, filename=true)
  WHERE regexp_matches(GT, '(^|[/|])[1-9]')
  GROUP BY filename)
```

bcftools on the joint file:

```bash
bcftools view --threads 2 -Ou <joint> \
  | bcftools query -f '[%SAMPLE\t%GT\n]' - \
  | awk -F'\t' '$2 ~ /(^|[\/|])[1-9]/{c[$1]++} END{print length(c)}'
```

### Q7. Alleles by superpopulation

**Access pattern.** Join with an external table.

**Question.** How are the alleles distributed among the five superpopulations?

**Value compared.** Number of distinct pairs (allele, superpopulation) with at least one carrier. VCF has no join, so bcftools makes one pass per superpopulation and the counts are added.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(*)
FROM (SELECT DISTINCT v.CHROM,v.POS,v.REF,v.alelo,p.superpopulation
  FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
    FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
      FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
        FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
          FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
            FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
              FROM read_parquet(<parquet_files>, filename=true)
              WHERE true)
            WHERE idx <= len(string_split(ALT, ','))))))) v
  JOIN read_csv('<populations.tsv>',delim='	',header=true) p ON regexp_extract(v.filename,'/([^/]+)[.]parquet$',1)=p.sample_id)
```

bcftools on the joint file:

```bash
{ bcftools view --threads 2 -S <samples_AFR.txt> --force-samples <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_AMR.txt> --force-samples <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_EAS.txt> --force-samples <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_EUR.txt> --force-samples <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_SAS.txt> --force-samples <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
} | awk '{s+=$1} END{print s+0}'
```

### Q8. Allele fraction above 0.9

**Access pattern.** Quality control, arithmetic on a FORMAT field.

**Question.** Which alleles have a carrier with almost all reads supporting the allele?

**Value compared.** Number of distinct alleles for which at least one carrier has AD(allele) / (AD(reference) + AD(allele)) above 0.9.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(*)
FROM (SELECT DISTINCT CHROM, POS, REF, alelo
  FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo
    FROM (SELECT CHROM, POS, r1, a1, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
      FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1
        FROM (SELECT CHROM, POS, REF, alelo, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
          FROM (SELECT DISTINCT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo
            FROM (SELECT CHROM, POS, REF, ALT, FMT_AD, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
              FROM read_parquet(<parquet_files>))
            WHERE idx <= len(string_split(ALT, ',')) AND FMT_AD IS NOT NULL AND len(FMT_AD) >= idx + 1 AND (FMT_AD[1] + FMT_AD[idx + 1]) > 0 AND CAST(FMT_AD[idx + 1] AS DOUBLE) / (FMT_AD[1] + FMT_AD[idx + 1]) > 0.9
            ORDER BY CHROM, POS, REF, alelo))))))
```

bcftools on the joint file:

```bash
bcftools norm --threads 2 -m -any -f <reference.fa> <joint> -Ou 2>/dev/null \
  | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt" & FORMAT/AD[:1] / (FORMAT/AD[:0] + FORMAT/AD[:1]) > 0.9)>=1' \
  | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'
```

### Q9. chrX sex check

**Access pattern.** Quality control, ratio per sample.

**Question.** Does the number of X chromosomes inferred from the genotypes match the registered sex?

**Value compared.** The query computes, for each sample, the ratio of heterozygous to homozygous or haploid genotypes on chrX; the value compared is the number of samples with a ratio below 0.2.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(*)
FROM (SELECT regexp_extract(filename, '/([^/]+)\.parquet$', 1) AS amostra, CAST(COUNT(*) FILTER (WHERE len(string_split(replace(GT, '|', '/'), '/')) = 2 AND string_split(replace(GT, '|', '/'), '/')[1] <> string_split(replace(GT, '|', '/'), '/')[2]) AS DOUBLE) / NULLIF(COUNT(*) FILTER (WHERE (string_split(replace(GT, '|', '/'), '/')[1] NOT IN ('0', '.')) AND (len(string_split(replace(GT, '|', '/'), '/')) = 1 OR string_split(replace(GT, '|', '/'), '/')[1] = string_split(replace(GT, '|', '/'), '/')[2])), 0) AS razao_het_hom
  FROM read_parquet(<parquet_files>, filename=true)
  WHERE CHROM = 'chrX'
  GROUP BY 1
  ORDER BY 1)
WHERE razao_het_hom IS NOT NULL AND razao_het_hom < 0.2
```

bcftools on the joint file:

```bash
bcftools view --threads 2 -Ou -r chrX <joint> \
  | bcftools query -f '[%SAMPLE\t%GT\n]' - 2>/dev/null \
  | LC_ALL=C awk -F'\t' '{a=$2; gsub(/\|/,"/",a); n=split(a,p,"/"); if(n==2 && p[1]!=p[2]) {het[$1]++; vis[$1]=1} else if(p[1]!="0" && p[1]!="." && (n==1 || p[1]==p[2])) {hom[$1]++; vis[$1]=1}} END{c=0; for(s in vis) if(hom[s]>0 && het[s]/hom[s]<0.2) c++; print c}'
```

### Q10. BAF interdecile range

**Access pattern.** Quality control, percentiles per sample.

**Question.** Is the allele fraction of the heterozygous genotypes of a sample too dispersed, as in contamination?

**Value compared.** The query computes, for each sample, the interdecile range (90th minus 10th percentile) of the allele fraction of its reference/alternative heterozygous genotypes with depth of at least 10; the value compared is the sum over the samples of the range rounded to three decimals and multiplied by 1,000, an integer that changes if any sample changes.

DuckDB on the per-sample Parquet files:

```sql
SELECT CAST(SUM(CAST(ROUND(idr_baf, 3) * 1000 AS BIGINT)) AS BIGINT)
FROM (SELECT amostra, quantile_cont(baf, 0.9) - quantile_cont(baf, 0.1) AS idr_baf
  FROM (SELECT amostra, CAST(alt AS DOUBLE) / (ref + alt) AS baf
    FROM (SELECT regexp_extract(filename, '/([^/]+)\.parquet$', 1) AS amostra, FMT_AD[1] AS ref, FMT_AD[(CASE WHEN string_split(replace(GT, '|', '/'), '/')[1] = '0' THEN TRY_CAST(string_split(replace(GT, '|', '/'), '/')[2] AS INTEGER) ELSE TRY_CAST(string_split(replace(GT, '|', '/'), '/')[1] AS INTEGER) END) + 1] AS alt
      FROM read_parquet(<parquet_files>, filename=true)
      WHERE (len(string_split(replace(GT, '|', '/'), '/')) = 2 AND ((string_split(replace(GT, '|', '/'), '/')[1] = '0' AND TRY_CAST(string_split(replace(GT, '|', '/'), '/')[2] AS INTEGER) >= 1) OR (string_split(replace(GT, '|', '/'), '/')[2] = '0' AND TRY_CAST(string_split(replace(GT, '|', '/'), '/')[1] AS INTEGER) >= 1))) AND FMT_AD IS NOT NULL AND len(FMT_AD) >= (CASE WHEN string_split(replace(GT, '|', '/'), '/')[1] = '0' THEN TRY_CAST(string_split(replace(GT, '|', '/'), '/')[2] AS INTEGER) ELSE TRY_CAST(string_split(replace(GT, '|', '/'), '/')[1] AS INTEGER) END) + 1)
    WHERE ref IS NOT NULL AND alt IS NOT NULL AND (ref + alt) >= 10)
  GROUP BY amostra
  HAVING COUNT(*) >= 2
  ORDER BY amostra)
WHERE idr_baf IS NOT NULL
```

bcftools on the joint file:

```bash
bcftools view --threads 2 -Ou <joint> \
  | bcftools query -i 'GT="RA"' -f '[%SAMPLE\t%GT\t%AD\n]' - 2>/dev/null \
  | LC_ALL=C awk -F'\t' '{split($2, g, /[\/|]/); i = (g[1]=="0") ? g[2] : g[1]; n = split($3, d, ","); if (i+1 > n) next; r = d[1]; a = d[i+1]; if (r=="." || a==".") next; t = r + a; if (t < 10) next; printf "%s\t%.6f\n", $1, a/t}' \
  | python q10_idr.py
```

VCF has no percentile function: the genotypes are written as text and the percentiles are computed by `q10_idr.py` (Section 4).

### Q11. Panel by superpopulation

**Access pattern.** Positional and join.

**Question.** How are the alleles of the five-gene panel distributed among the superpopulations?

**Value compared.** As Q7, restricted to the five regions of the panel.

DuckDB on the per-sample Parquet files:

```sql
SELECT COUNT(*)
FROM (SELECT DISTINCT v.CHROM,v.POS,v.REF,v.alelo,p.superpopulation
  FROM (SELECT CHROM, POS + p AS POS, r1[p + 1:] AS REF, a1[p + 1:] AS alelo, filename
    FROM (SELECT CHROM, POS, r1, a1, filename, CASE WHEN least(len(r1), len(a1)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(r1), len(a1))), i -> r1[i] = a1[i]), false) - 1, least(len(r1), len(a1)) - 1) END AS p
      FROM (SELECT CHROM, POS, left(REF, len(REF) - k) AS r1, left(alelo, len(alelo) - k) AS a1, filename
        FROM (SELECT CHROM, POS, REF, alelo, filename, CASE WHEN least(len(REF), len(alelo)) <= 1 THEN 0 ELSE coalesce(list_position(list_transform(range(1, least(len(REF), len(alelo))), i -> REF[len(REF) - i + 1] = alelo[len(alelo) - i + 1]), false) - 1, least(len(REF), len(alelo)) - 1) END AS k
          FROM (SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename
            FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter(list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), i -> i IS NOT NULL AND i >= 1))) AS idx
              FROM read_parquet(<parquet_files>, filename=true)
              WHERE true AND ((CHROM='chr17' AND POS BETWEEN 43044296 AND 43125483) OR (CHROM='chr13' AND POS BETWEEN 32315475 AND 32400266) OR (CHROM='chr17' AND POS BETWEEN 7661780 AND 7687550) OR (CHROM='chr11' AND POS BETWEEN 108222485 AND 108369102) OR (CHROM='chr22' AND POS BETWEEN 28687821 AND 28741601)))
            WHERE idx <= len(string_split(ALT, ','))))))) v
  JOIN read_csv('<populations.tsv>',delim='	',header=true) p ON regexp_extract(v.filename,'/([^/]+)[.]parquet$',1)=p.sample_id)
```

bcftools on the joint file:

```bash
{ bcftools view --threads 2 -S <samples_AFR.txt> --force-samples -R <panel.bed> <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_AMR.txt> --force-samples -R <panel.bed> <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_EAS.txt> --force-samples -R <panel.bed> <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_EUR.txt> --force-samples -R <panel.bed> <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
  bcftools view --threads 2 -S <samples_SAS.txt> --force-samples -R <panel.bed> <joint> -Ou \
      | bcftools norm --threads 2 -m -any -f <reference.fa> -Ou 2>/dev/null \
      | bcftools view --threads 2 -H -G -i 'N_PASS(GT="alt")>=1' \
      | LC_ALL=C awk -F'\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}';
} | awk '{s+=$1} END{print s+0}'
```

## 4. Programs called by the commands

The comments of the two programs were removed; the code is unchanged.

**`q5_singletons.awk` (Q5).** Reads one line per record, `CHROM:POS:REF:ALT<TAB>SAMPLE,SAMPLE,...`, sorted by position, gathers the carriers of each allele across the records of the same position, and prints the number of alleles with one carrier.

```awk
function fecha(   a) { for (a in c) if (c[a] == 1) u++; delete c; delete v }
BEGIN { FS = "\t" }
{
  split($1, f, ":"); pos = f[1] ":" f[2]
  if (pos != ult) { fecha(); ult = pos }
  n = split($2, s, ",")
  for (i = 1; i <= n; i++) if (s[i] != "") { k = $1 SUBSEP s[i]; if (!(k in v)) { v[k] = 1; c[$1]++ } }
}
END { fecha(); print u + 0 }
```

**`q10_idr.py` (Q10).** Reads one line per heterozygous genotype, `SAMPLE<TAB>allele fraction`, and prints the sum over the samples of the interdecile range rounded to three decimals and multiplied by 1,000.

```python
import os
import sys
from array import array
import numpy as np

def main() -> int:
    por_amostra: dict[str, array] = {}
    lidas = descartadas = 0
    for linha in sys.stdin:
        lidas += 1
        try:
            amostra, baf = linha.rstrip('\n').split('\t')
            valor = float(baf)
        except ValueError:
            descartadas += 1
            continue
        alvo = por_amostra.get(amostra)
        if alvo is None:
            alvo = por_amostra[amostra] = array('d')
        alvo.append(valor)
    if lidas and descartadas == lidas:
        print(f'ERRO: todas as {lidas} linhas foram rejeitadas', file=sys.stderr)
        return 1
    if descartadas:
        print(f'AVISO: {descartadas}/{lidas} linhas descartadas', file=sys.stderr)
    total, n = (0, 0)
    for valores in por_amostra.values():
        if len(valores) < 2:
            continue
        a = np.frombuffer(valores, dtype=np.float64)
        idr = float(np.percentile(a, 90) - np.percentile(a, 10))
        total += int(round(idr, 3) * 1000)
        n += 1
    if n == 0:
        print('ERRO: nenhuma amostra com dois ou mais heterozigotos', file=sys.stderr)
        return 1
    print(total)
    return 0
if __name__ == '__main__':
    sys.exit(main())
```

Generated on 05 December 2026 from the code of campaign `v3_20261202`.
