# Duplex cfDNA Denoising Pipeline

Tumor-naive SNV detection from duplex-sequenced cfDNA (Illumina, UMI-based).

## Pipeline overview

```
marked BAM (RX tag)
    │
    ▼
[umi.smk] GroupReadsByUmi → CollectDuplexMetrics
    │
    ▼
[umi.smk] CallDuplexConsensusReads → FilterConsensusReads
    │
    ▼
[align.smk] Realign DCS BAM (BWA-MEM + ZipperBams) → sort + index
    │
    ▼
[mpileup.smk] samtools mpileup
              (MAPQ≥60, BQ≥40, +NM tag, +TLEN, +BP, +QNAME)
    │
    ▼
[variants.smk] Extract SNVs (awk)
               Filters: trim_bp, NM≤2, TLEN≤200, AF≤0.2
               Duplex validation: /A + /B strands required
    │
    ▼
[variants.smk] Filter germline (patient VCF)
    │
    ▼
[variants.smk] Filter gnomAD
    │
    ▼
[signatures.smk] Trinucleotide frequencies + signature fitting (R)
```

## Key denoising filters

| Filter | Value | Source of error eliminated |
|--------|-------|---------------------------|
| MAPQ ≥ 60 | mpileup -q | Multi-mapping reads |
| BQ ≥ 40 | mpileup -Q | Low quality bases |
| NM ≤ 2 | awk | Chimeric / highly damaged reads |
| TLEN ≤ 200 | awk | Non-cfDNA contamination |
| trim 20 bp | awk | End-of-read errors |
| /A + /B required | awk | Single-strand artifacts (oxidation, deamination) |
| AF ≤ 0.2 | awk | Germline heterozygotes |
| Patient VCF | bcftools | Known germline variants |
| gnomAD | bcftools | Population germline variants |

## Usage

### Single sample
```bash
snakemake --config sample="orl_300245_moh101_tp0" \
          --cores 16 \
          --use-conda \
          -p
```
snakemake --profile workflow/profiles/default --rerun-incomplete --keep-going -n


### Multiple samples (defined in config)
```bash
snakemake --cores 32 --use-conda -p
```

### SLURM
```bash
snakemake \
    --cluster "sbatch --mem={resources.mem_mb}M --cpus-per-task={threads} --time={resources.runtime}" \
    --jobs 20 \
    --cores 1 \
    -p
```

## Required resources

- `resources/hg38/Homo_sapiens_assembly38.fasta` + BWA index
- `resources/signatures.genome.cosmic.v3.2.march2021.grch38.rda`
  Download: https://cancer.sanger.ac.uk/signatures/downloads/
- gnomAD VCF (AF ≥ 0.001 filter recommended)
- Patient germline VCF (PBMC or cohort)

## R dependencies

```r
install.packages(c("data.table", "ggplot2", "stringr"))
BiocManager::install(c("deconstructSigs", "BSgenome.Hsapiens.UCSC.hg38"))
```

## Signatures for ORL cancer

| Signature | Process |
|-----------|---------|
| SBS2 | APOBEC mutagenesis (C>T) |
| SBS13 | APOBEC mutagenesis (C>G) |
| SBS4 | Tobacco / smoking |
| SBS7a/7b | UV damage (if relevant) |

## Input BAM requirements

- Paired-end Illumina
- UMI trimmed and added as `RX` tag
- Duplicate marked
- Expected path: `results/{sample}/{sample}.marked.bam`
