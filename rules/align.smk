############################################
# rules/align.smk
# Réalignement BWA-MEM + ZipperBams + tri + statistiques BAM
# Commun à DCS et SSC
############################################


# ══════════════════════════════════════════
# Réalignement DCS
# ══════════════════════════════════════════

rule align_dcs:
    input:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.filtered.bam",
        ref = REF
    output:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam",
        bai = "results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam.csi"
    threads: config["threads_align"]
    resources:
        mem_mb  = 64000,
        runtime = 480
    log: "results/{sample}/logs/align_dcs.log"
    shell:
        """
        module load bwa samtools java

        # Extraction des reads → réalignement → ZipperBams (restaure les tags consensus) → tri
        samtools fastq {input.bam} \
        | bwa mem \
            -t {threads} \
            -p \
            -K 150000000 \
            -Y \
            {input.ref} - \
        | java -Xmx4g -jar {FGBIO} \
            --compression 0 \
            --async-io \
            ZipperBams \
            --unmapped          {input.bam} \
            --ref               {input.ref} \
            --tags-to-reverse   Consensus \
            --tags-to-revcomp   Consensus \
        | samtools sort \
            --threads {threads} \
            -o {output.bam} \
            --write-index \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# Réalignement SSC
# ══════════════════════════════════════════

rule align_ssc:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.filtered.bam",
        ref = REF
    output:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam.csi"
    threads: config["threads_align"]
    resources:
        mem_mb  = 64000,
        runtime = 480
    log: "results/{sample}/logs/align_ssc.log"
    shell:
        """
        module load bwa samtools java

        # Extraction des reads → réalignement → ZipperBams (restaure les tags consensus) → tri
        samtools fastq {input.bam} \
        | bwa mem \
            -t {threads} \
            -p \
            -K 150000000 \
            -Y \
            {input.ref} - \
        | java -Xmx4g -jar {FGBIO} \
            --compression 0 \
            --async-io \
            ZipperBams \
            --unmapped          {input.bam} \
            --ref               {input.ref} \
            --tags-to-reverse   Consensus \
            --tags-to-revcomp   Consensus \
        | samtools sort \
            --threads {threads} \
            -o {output.bam} \
            --write-index \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# Statistiques BAM — DCS
# ══════════════════════════════════════════

rule bam_stats_dcs:
    input:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam",
        bai = "results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam.csi"
    output:
        flagstat = "results/{sample}/metrics/{sample}.dcs.flagstat.txt",
        stats    = "results/{sample}/metrics/{sample}.dcs.stats.txt",
        idxstats = "results/{sample}/metrics/{sample}.dcs.idxstats.txt"
    threads: config["threads_stats"]
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/bam_stats_dcs.log"
    shell:
        """
        module load samtools

        samtools flagstat -@ {threads} {input.bam} > {output.flagstat}
        samtools stats    -@ {threads} {input.bam} > {output.stats}
        samtools idxstats               {input.bam} > {output.idxstats}
        """


# ══════════════════════════════════════════
# Statistiques BAM — SSC / SSC_fwd / SSC_rev
# ══════════════════════════════════════════

rule bam_stats_ssc:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam.csi"
    output:
        flagstat = "results/{sample}/metrics/{sample}.ssc.flagstat.txt",
        stats    = "results/{sample}/metrics/{sample}.ssc.stats.txt",
        idxstats = "results/{sample}/metrics/{sample}.ssc.idxstats.txt"
    threads: config["threads_stats"]
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/bam_stats_ssc.log"
    shell:
        """
        module load samtools

        samtools flagstat -@ {threads} {input.bam} > {output.flagstat}
        samtools stats    -@ {threads} {input.bam} > {output.stats}
        samtools idxstats               {input.bam} > {output.idxstats}
        """


rule bam_stats_ssc_fwd:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc_fwd.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc_fwd.filtered.sorted.bam.csi"
    output:
        flagstat = "results/{sample}/metrics/{sample}.ssc_fwd.flagstat.txt",
        stats    = "results/{sample}/metrics/{sample}.ssc_fwd.stats.txt",
        idxstats = "results/{sample}/metrics/{sample}.ssc_fwd.idxstats.txt"
    threads: config["threads_stats"]
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/bam_stats_ssc_fwd.log"
    shell:
        """
        module load samtools

        samtools flagstat -@ {threads} {input.bam} > {output.flagstat}
        samtools stats    -@ {threads} {input.bam} > {output.stats}
        samtools idxstats               {input.bam} > {output.idxstats}
        """


rule bam_stats_ssc_rev:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc_rev.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc_rev.filtered.sorted.bam.csi"
    output:
        flagstat = "results/{sample}/metrics/{sample}.ssc_rev.flagstat.txt",
        stats    = "results/{sample}/metrics/{sample}.ssc_rev.stats.txt",
        idxstats = "results/{sample}/metrics/{sample}.ssc_rev.idxstats.txt"
    threads: config["threads_stats"]
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/bam_stats_ssc_rev.log"
    shell:
        """
        module load samtools

        samtools flagstat -@ {threads} {input.bam} > {output.flagstat}
        samtools stats    -@ {threads} {input.bam} > {output.stats}
        samtools idxstats               {input.bam} > {output.idxstats}
        """
