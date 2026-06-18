############################################
# rules/umi.smk
# Regroupement des reads par UMI (étapes communes DCS et SSC)
#
# Étapes suivantes selon le type de consensus :
#   DCS → rules/dcs.smk
#   SSC → rules/ssc.smk
############################################

FGBIO  = config["fgbio_jar"]
MEM_UMI  = config["mem_umi"]
MEM_DEDUP = config["mem_dedup"]


# ══════════════════════════════════════════
# 1. Regroupement des reads par UMI
#    Ajoute le tag MI — relie les brins Watson/Crick
# ══════════════════════════════════════════

rule group_reads_by_umi:
    input:
        bam = lambda wc: config["input_bams"][wc.sample]
    output:
        bam = "results/{sample}/umi/{sample}.grouped.bam"
    threads: config["threads_umi"]
    resources:
        mem_mb  = 200000,
        runtime = 860
    log: "results/{sample}/logs/group_reads_by_umi.log"
    shell:
        """
        module load java/21.0.1
        module load samtools

        samtools view -f 3 -b {input.bam} \
        | java -Xmx180g -jar ~/bin/fgbio-4.0.0.jar \
            GroupReadsByUmi \
            --input    /dev/stdin \
            --output   {output.bam} \
            --strategy paired \
            --edits    1 \
            --threads  {threads} \
            --raw-tag  RX \
        2> {log}
        """

# ══════════════════════════════════════════
# 2. Collecte des metriques QC duplex
#    A executer sur le BAM groupe (avant consensus)
# ══════════════════════════════════════════

rule collect_duplex_metrics:
    input:
        bam = "results/{sample}/umi/{sample}.grouped.bam"
    output:
        family_sizes       = "results/{sample}/metrics/{sample}.family_sizes.txt",
        duplex_family_sizes= "results/{sample}/metrics/{sample}.duplex_family_sizes.txt",
        duplex_yield       = "results/{sample}/metrics/{sample}.duplex_yield_metrics.txt",
        umi_counts         = "results/{sample}/metrics/{sample}.umi_counts.txt",
        qc_pdf             = "results/{sample}/metrics/{sample}.duplex_qc.pdf"
    threads: 2
    resources:
        mem_mb  = 32000,
        runtime = 240
    log: "results/{sample}/logs/collect_duplex_metrics.log"
    shell:
        """
        module load java/21.0.1
        module load r

        mkdir -p results/{wildcards.sample}/metrics

        java -jar {FGBIO} \
            CollectDuplexSeqMetrics \
            --input       {input.bam} \
            --output      results/{wildcards.sample}/metrics/{wildcards.sample} \
            --min-ab-reads 1 \
            --min-ba-reads 1 \
        2>&1 | tee {log}
        """

