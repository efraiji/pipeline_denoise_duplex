#!/bin/bash
#SBATCH --account=def-acheng
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --job-name=haplotypecaller
#SBATCH --output=logs/haplotypecaller_%j.out

module load gatk samtools

SAMPLE="orl_300066_moh7_tp0"
BAM="/home/elenaf/links/projects/def-acheng/data/ORL/tumors_sharing/MoHQ-CM-5-7-97368-1DN.bam"
REF="/home/elenaf/links/projects/def-acheng/resources/hg38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
OUTDIR="results/${SAMPLE}/germline"

mkdir -p ${OUTDIR} logs

gatk HaplotypeCaller \
    -R ${REF} \
    -I ${BAM} \
    -O ${OUTDIR}/${SAMPLE}.germline.haplotype.vcf.gz \
    -stand-call-conf 0 \
    --min-base-quality-score 0 \
    --native-pair-hmm-threads 4 \
    2>&1 | tee ${OUTDIR}/${SAMPLE}.haplotypecaller.log

bcftools index --tbi ${OUTDIR}/${SAMPLE}.germline.haplotype.vcf.gz