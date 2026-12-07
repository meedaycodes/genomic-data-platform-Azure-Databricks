# Genomic data platform

A 1000 Genomes-style variant pipeline on Spark: VCF → bronze/silver/gold, with
quality control (Mendelian errors, call rate, Ti/Tv), allele frequencies and
consent-aware access. Synthetic or public data only.

## Setup

Requirements: [uv](https://docs.astral.sh/uv/), Java 21 (for Spark), macOS or Linux.

```bash
uv sync                                    # Python 3.12 + PySpark 4.1.0 + dev tools into .venv
uv run pytest -q                           # tests (first run starts a JVM; a few seconds)
uv run ruff check .                        # lint
uv run python data_gen/generate.py --seed 42   # synthetic data → data/synthetic/
```

## Synthetic data

`data_gen/generate.py` writes a small chr22 cohort (trios + unrelated samples) with
deliberately planted defects, plus `manifest.json` listing each one as ground truth.
The same seed always gives byte-identical files.

| File | Contents |
| --- | --- |
| `chr22.GRCh38.vcf` | Main cohort: duplicates, multi-allelic sites, missing genotypes, Mendelian errors, one low-call-rate sample, malformed lines |
| `chr22.GRCh37.vcf` | Same cohort on the wrong reference build |
| `samples.tsv` | Sample metadata: family, population, sex |
| `pedigree.ped` | Family relationships |
| `manifest.json` | Config and every planted defect |

## Pipeline

```bash
VCF=data/synthetic/chr22.GRCh38.vcf
uv run python -m genomics.ingest $VCF --out data/lake            # VCF → bronze + quarantine
uv run python -m genomics.silver data/lake --vcf $VCF            # bronze → silver
uv run python -m genomics.catalog data/lake                      # views + QC summary
```

| Table (under `data/lake/`) | Grain | Notes |
| --- | --- | --- |
| `bronze_variants` | one row per well-formed VCF line | genotypes kept as an array; `reference_build` on every row |
| `quarantine` | one row per malformed line | raw line, source file, reason |
| `silver_variants` | one row per (chrom, pos, ref, alt) | multi-allelic sites split; deterministic dedup; partitioned by `chrom` |
| `silver_genotypes` | one row per (variant, sample) | `alt_count` null when missing; partitioned by `chrom` |

Every step is safe to rerun: outputs are overwritten (silver per chromosome partition),
and a wrong or mixed reference build is refused before anything is written.

