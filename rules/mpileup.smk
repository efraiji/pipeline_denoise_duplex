############################################
# rules/mpileup.smk
# Génération du mpileup global et DCS, splitté par chromosome
#
# Chaîne :
#   mpileup (per-chrom)     → results/{sample}/pileup/per_chrom/{sample}.{chrom}.mpileup.gz
#   concat_mpileup          → results/{sample}/pileup/{sample}.mpileup.gz
#
#   mpileup_dcs (per-chrom) → results/{sample}/pileup/per_chrom/{sample}_dcs.{chrom}.mpileup.gz
#   concat_mpileup_dcs      → results/{sample}/pileup/{sample}_dcs.mpileup.gz
############################################

MIN_MAPQ = config["min_mapq"]
MIN_BQ   = config["min_bq"]

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

wildcard_constraints:
    chrom = r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)"


# ══════════════════════════════════════════
# mpileup global (marked.bam) — par chromosome
# ══════════════════════════════════════════

rule mpileup:
    input:
        bam = lambda wc: config["input_bams"][wc.sample],
        bai = lambda wc: config["input_bams"][wc.sample] + ".bai",
        ref = REF
    output:
        mpileup = "results/{sample}/pileup/per_chrom/{sample}.{chrom}.mpileup.gz"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 180
    log: "results/{sample}/logs/mpileup.{chrom}.log"
    shell:
        """
        module load samtools htslib

        mkdir -p results/{wildcards.sample}/pileup/per_chrom

        {{
            echo "=== mpileup : paramètres ==="
            echo "Sample  : {wildcards.sample}"
            echo "Chrom   : {wildcards.chrom}"
            echo "MIN_MAPQ: {MIN_MAPQ}"
            echo "MIN_BQ  : {MIN_BQ}"
        }} > {log}

        samtools view -h {input.bam} {wildcards.chrom} \
        | awk 'BEGIN {{OFS="\\t"}} /^@/ {{print; next}} {{tlen=($9<0)?-$9:$9; print $0 "\\tTL:i:" tlen}}' \
        | samtools mpileup \
            -f {input.ref} \
            --output-BP \
            --output-MQ \
            --output-QNAME \
            --output-extra FLAG,MAPQ,NM,TL,cM \
            --no-output-ins \
            --no-output-ins \
            --no-output-del \
            --no-output-del \
            --no-output-ends \
            --ignore-overlaps-removal \
            -q {MIN_MAPQ} \
            -Q {MIN_BQ} \
            - \
        | awk -F'\\t' -v OFS='\\t' '{{s=$5; n=gsub(/[ACGTacgt]/,"x",s); vaf=($4>0)?n/$4:0; printf "%s\\t%.4f\\n",$0,vaf}}' \
        | bgzip > {output.mpileup} \
        2>&1 | tee -a {log}
        """


# ══════════════════════════════════════════
# Concaténation mpileup global
# ══════════════════════════════════════════

rule concat_mpileup:
    input:
        chroms = expand(
            "results/{{sample}}/pileup/per_chrom/{{sample}}.{chrom}.mpileup.gz",
            chrom=CHROMS,
        )
    output:
        mpileup = "results/{sample}/pileup/{sample}.mpileup.gz"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 60
    log: "results/{sample}/logs/concat_mpileup.log"
    shell:
        """
        {{
            echo "=== concat_mpileup ==="
            echo "Sample : {wildcards.sample}"
            echo "Chroms : {CHROMS}"
            echo "Output : {output.mpileup}"
            echo "=========================="
        }} > {log}

        cat {input.chroms} > {output.mpileup} 2>> {log}
        """


# ══════════════════════════════════════════
# mpileup DCS (grouped.bam) — par chromosome
# ══════════════════════════════════════════

rule mpileup_dcs:
    input:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.final.bam",
        bai = "results/{sample}/umi_dcs/{sample}_dcs.final.bam.csi",
        ref = REF
    output:
        mpileup = "results/{sample}/pileup_dcs/per_chrom/{sample}_dcs.{chrom}.mpileup.gz"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 180
    log: "results/{sample}/logs/mpileup_dcs.{chrom}.log"
    shell:
        """
        module load samtools htslib

        mkdir -p results/{wildcards.sample}/pileup_dcs/per_chrom

        {{
            echo "=== mpileup_dcs : paramètres ==="
            echo "Sample  : {wildcards.sample}"
            echo "Chrom   : {wildcards.chrom}"
            echo "MIN_MAPQ: {MIN_MAPQ}"
            echo "MIN_BQ  : {MIN_BQ}"
        }} > {log}

        samtools view -h {input.bam} {wildcards.chrom} \
        | awk 'BEGIN {{OFS="\\t"}} /^@/ {{print; next}} {{tlen=($9<0)?-$9:$9; print $0 "\\tTL:i:" tlen}}' \
        | samtools mpileup \
            -f {input.ref} \
            --output-BP \
            --output-MQ \
            --output-QNAME \
            --output-extra FLAG,MAPQ,NM,TL,cM \
            --no-output-ins \
            --no-output-ins \
            --no-output-del \
            --no-output-del \
            --no-output-ends \
            --ignore-overlaps-removal \
            -q {MIN_MAPQ} \
            -Q {MIN_BQ} \
            - \
        | bgzip > {output.mpileup} \
        2>&1 | tee -a {log}
        """


# ══════════════════════════════════════════
# Concaténation mpileup DCS
# ══════════════════════════════════════════

rule concat_mpileup_dcs:
    input:
        chroms = expand(
            "results/{{sample}}/pileup_dcs/per_chrom/{{sample}}_dcs.{chrom}.mpileup.gz",
            chrom=CHROMS,
        )
    output:
        mpileup = "results/{sample}/pileup_dcs/{sample}_dcs.mpileup.gz"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 60
    log: "results/{sample}/logs/concat_mpileup_dcs.log"
    shell:
        """
        {{
            echo "=== concat_mpileup_dcs ==="
            echo "Sample : {wildcards.sample}"
            echo "Chroms : {CHROMS}"
            echo "Output : {output.mpileup}"
            echo "=========================="
        }} > {log}

        cat {input.chroms} > {output.mpileup} 2>> {log}
        """

# ══════════════════════════════════════════
# mpileup germline (BAM normal / PBMC) — par chromosome
# Aucun filtre : MAPQ = 0, BQ = 0
# ══════════════════════════════════════════

rule mpileup_germline:
    input:
        bam = lambda wc: config["normal_bams"][wc.sample],
        bai = lambda wc: config["normal_bams"][wc.sample] + ".bai",
        ref = REF
    output:
        mpileup = "results/{sample}/pileup_germline/per_chrom/{sample}_germline.{chrom}.mpileup.gz"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 760
    log: "results/{sample}/logs/mpileup_germline.{chrom}.log"
    shell:
        """
        module load samtools htslib

        mkdir -p results/{wildcards.sample}/pileup_germline/per_chrom

        {{
            echo "=== mpileup_germline : aucun filtre ==="
            echo "Sample  : {wildcards.sample}"
            echo "Chrom   : {wildcards.chrom}"
            echo "MIN_MAPQ: 0"
            echo "MIN_BQ  : 0"
        }} > {log}

        samtools mpileup \
            -f {input.ref} \
            -r {wildcards.chrom} \
            --no-output-ins \
            --no-output-ins \
            --no-output-del \
            --no-output-del \
            --no-output-ends \
            --ignore-overlaps-removal \
            -q 0 \
            -Q 0 \
            {input.bam} \
        | bgzip > {output.mpileup} \
        2>&1 | tee -a {log}
        """


# ══════════════════════════════════════════
# Concaténation mpileup germline
# ══════════════════════════════════════════

rule concat_mpileup_germline:
    input:
        chroms = expand(
            "results/{{sample}}/pileup_germline/per_chrom/{{sample}}_germline.{chrom}.mpileup.gz",
            chrom=CHROMS,
        )
    output:
        mpileup = "results/{sample}/pileup_germline/{sample}_germline.mpileup.gz"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 60
    log: "results/{sample}/logs/concat_mpileup_germline.log"
    shell:
        """
        {{
            echo "=== concat_mpileup_germline ==="
            echo "Sample : {wildcards.sample}"
            echo "Chroms : {CHROMS}"
            echo "Output : {output.mpileup}"
            echo "==============================="
        }} > {log}

        cat {input.chroms} > {output.mpileup} 2>> {log}
        """