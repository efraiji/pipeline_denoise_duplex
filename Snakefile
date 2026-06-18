############################################
# Pipeline de débruitage cfDNA duplex
############################################

import os
from snakemake.utils import min_version
min_version("6.0")

configfile: "config/config.yaml"

SAMPLES = [config["sample"]] if "sample" in config else config["samples"]
REF     = config["ref"]

include: "rules/umi.smk"
include: "rules/dcs.smk"
include: "rules/align.smk"
include: "rules/mpileup.smk"
include: "rules/signatures.smk"

rule all:
    input:
        expand("results/{sample}/pileup/{sample}.mpileup.gz",
               sample=SAMPLES),
        expand("results/{sample}/pileup_dcs/{sample}_dcs.mpileup.gz",
               sample=SAMPLES),
        expand("results/{sample}/variants_dcs/per_chrom/{sample}_dcs.{chrom}.snvs.vcf.gz",
               sample=SAMPLES, chrom=CHROMS),
        expand("results/{sample}/variants_dcs/blacklist/per_chrom/{sample}_dcs.{chrom}.snvs.blacklist_filtered.vcf.gz",
               sample=SAMPLES, chrom=CHROMS),
        expand("results/{sample}/variants_dcs/gnomad/per_chrom/{sample}_dcs.{chrom}.snvs.gnomad_filtered.vcf.gz",
               sample=SAMPLES, chrom=CHROMS),
        expand("results/{sample}/variants_dcs/af_germline/per_chrom/{sample}_dcs.{chrom}.snvs.filtered.vcf.gz",
               sample=SAMPLES, chrom=CHROMS),
        expand("results/{sample}/variants_dcs/{sample}_dcs.snvs.filtered.vcf.gz",
               sample=SAMPLES),
        expand("results/{sample}/signatures/{sample}.mut_matrix.tsv",
               sample=SAMPLES),
        expand("results/{sample}/signatures/{sample}.trinucleotides.txt",
               sample=SAMPLES),
        expand("results/{sample}/signatures/{sample}.trinucleotides.pdf",
               sample=SAMPLES),
        *([expand("results/{sample}/signatures/{sample}.cosine_similarity.tsv", sample=SAMPLES),
           expand("results/{sample}/signatures/{sample}.cosine_similarity.pdf", sample=SAMPLES)]
          if config.get("tumor_matrices") else []),
      

        # ── DCS : BAM aligné + stats + variants débruités ──
        # expand("results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam",          sample=SAMPLES),
        # expand("results/{sample}/metrics/{sample}.dcs.flagstat.txt",                  sample=SAMPLES),
        # expand("results/{sample}/variants/{sample}_dcs.snvs.tsv",    sample=SAMPLES),

        # ── Métriques QC duplex ──
        # expand("results/{sample}/metrics/{sample}.duplex_yield_metrics.txt", sample=SAMPLES),
        # expand("results/{sample}/metrics/{sample}.family_sizes.txt",         sample=SAMPLES),

        # ── VCF germinal (si use_matched_normal: true) ──
        # *([expand("results/{sample}/germline/{sample}.germline.vcf.gz", sample=SAMPLES)]
        #   if config.get("use_matched_normal", False) else []),


       