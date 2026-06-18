#!/bin/bash
#SBATCH --account=def-acheng
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=10:00:00
#SBATCH --job-name=extract_germline
#SBATCH --output=logs/extract_germline_%j.out

module load bcftools samtools

SAMPLE="orl_300066_moh7_tp0"
BAM="/home/elenaf/links/projects/def-acheng/data/ORL/tumors_sharing/MoHQ-CM-5-7-97368-1DN.bam"
REF="/home/elenaf/links/projects/def-acheng/resources/hg38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
OUTDIR="results/${SAMPLE}/germline"

mkdir -p ${OUTDIR}

bcftools mpileup \
    --fasta-ref  ${REF} \
    --max-depth  1000000 \
    --annotate   AD,DP \
    ${BAM} \
| bcftools call \
    --multiallelic-caller \
    --variants-only \
    --output-type z \
    --output ${OUTDIR}/${SAMPLE}.germline_v2.vcf.gz && \

bcftools index --tbi ${OUTDIR}/${SAMPLE}.germline_v2.vcf.gz