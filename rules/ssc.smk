############################################
# rules/ssc.smk
# Étapes spécifiques au consensus simple-brin (2SSC)
#
# Pipeline SSC :
#   grouped.bam
#       │
#       ▼  CallMolecularConsensusReads --min-reads 2
#   umi_ssc/{sample}_ssc.bam
#       │
#       ▼  FilterConsensusReads (sans --require-single-strand-agreement)
#   umi_ssc/{sample}_ssc.filtered.bam
#       │ (align.smk)
#       ▼  BWA-MEM + ZipperBams + sort
#   umi_ssc/{sample}_ssc.filtered.sorted.bam
#       │
#       ├── split MI:Z:*/A → umi_ssc/{sample}_ssc_fwd.filtered.sorted.bam
#       └── split MI:Z:*/B → umi_ssc/{sample}_ssc_rev.filtered.sorted.bam
#       │ (mpileup.smk)
#       ▼  mpileup → extract_snvs_ssc (ici)
#   variants/{sample}_{ssc_type}.snvs.tsv
#       │ (variants.smk)
#       ▼  filter_germline → filter_gnomad
#   variants/{sample}_{ssc_type}.denoised.non_germline.tsv
#
# Le tag MI:Z:N/A ou N/B créé par GroupReadsByUmi --strategy paired
# est préservé à travers CallMolecularConsensusReads + ZipperBams,
# ce qui permet le split forward/reverse après alignement.
############################################

SSC_TYPES = ["ssc", "ssc_fwd", "ssc_rev"]

wildcard_constraints:
    ssc_type = r"ssc(_fwd|_rev)?"


# ══════════════════════════════════════════
# 1. Appel du consensus simple-brin (2SSC)
#    --min-reads 2 = au moins 2 reads bruts par famille MI
#    Contrairement à CallDuplexConsensusReads, /A et /B sont
#    traités comme des familles séparées (pas de pairing duplex).
# ══════════════════════════════════════════

rule call_ssc_consensus:
    input:
        bam = "results/{sample}/umi/{sample}.grouped.bam"
    output:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.bam"
    threads: 4
    resources:
        mem_mb  = 32000,
        runtime = 360
    log: "results/{sample}/logs/call_ssc_consensus.log"
    shell:
        """
        module load java/21.0.1

        mkdir -p results/{wildcards.sample}/umi_ssc

        java -jar {FGBIO} \
            CallMolecularConsensusReads \
            --input     {input.bam} \
            --output    {output.bam} \
            --min-reads 2 \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# 2. Filtre des reads consensus SSC
#    Identique à filter_consensus_reads (DCS) sauf que
#    --require-single-strand-agreement est absent :
#    SSC est simple-brin par définition.
# ══════════════════════════════════════════

rule filter_ssc_consensus:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.bam",
        ref = REF
    output:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.filtered.bam"
    threads: 8
    resources:
        mem_mb  = 16000,
        runtime = 120
    log: "results/{sample}/logs/filter_ssc_consensus.log"
    shell:
        """
        module load java/21.0.1
        export JAVA_TOOL_OPTIONS="-Xmx12g"

        java -jar {FGBIO} \
            FilterConsensusReads \
            --input                  {input.bam} \
            --output                 {output.bam} \
            --ref                    {input.ref} \
            --min-reads              2 \
            --max-read-error-rate    0.025 \
            --max-base-error-rate    0.1 \
            --min-base-quality       30 \
            --min-mean-base-quality  30 \
            --max-no-calls           0.1 \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# 3. Split du 2SSC en forward (/A) et reverse (/B)
#    Le tag MI:Z:N/A ou N/B est préservé à travers
#    CallMolecularConsensusReads + ZipperBams.
# ══════════════════════════════════════════

rule split_ssc_forward:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam.csi"
    output:
        bam = "results/{sample}/umi_ssc/{sample}_ssc_fwd.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc_fwd.filtered.sorted.bam.csi"
    threads: config["threads_align"]
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/split_ssc_forward.log"
    shell:
        r"""
        module load samtools

        samtools view -h {input.bam} \
        | awk 'BEGIN {{OFS="\t"}}
               /^@/ {{print; next}}
               {{
                   for (i = 12; i <= NF; i++) {{
                       if ($i ~ /^MI:Z:.*\/A$/) {{ print; next }}
                   }}
               }}' \
        | samtools sort \
            --threads {threads} \
            -o {output.bam} \
            --write-index \
        2>&1 | tee {log}
        """


rule split_ssc_reverse:
    input:
        bam = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc.filtered.sorted.bam.csi"
    output:
        bam = "results/{sample}/umi_ssc/{sample}_ssc_rev.filtered.sorted.bam",
        bai = "results/{sample}/umi_ssc/{sample}_ssc_rev.filtered.sorted.bam.csi"
    threads: config["threads_align"]
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/split_ssc_reverse.log"
    shell:
        r"""
        module load samtools

        samtools view -h {input.bam} \
        | awk 'BEGIN {{OFS="\t"}}
               /^@/ {{print; next}}
               {{
                   for (i = 12; i <= NF; i++) {{
                       if ($i ~ /^MI:Z:.*\/B$/) {{ print; next }}
                   }}
               }}' \
        | samtools sort \
            --threads {threads} \
            -o {output.bam} \
            --write-index \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# 4. Extraction des SNV SSC
#    Pas de validation /A + /B : SSC est simple-brin
#    par construction (ssc_fwd ne verra que /A,
#    ssc_rev que /B, ssc les deux sans contrainte).
# ══════════════════════════════════════════

rule extract_snvs_ssc:
    input:
        mpileup = "results/{sample}/pileup/{sample}_{ssc_type}.mpileup.gz"
    output:
        snvs = "results/{sample}/variants/{sample}_{ssc_type}.snvs.tsv"
    threads: 1
    resources:
        mem_mb  = 8000,
        runtime = 120
    log: "results/{sample}/logs/extract_snvs_{ssc_type}.log"
    shell:
        r"""
        mkdir -p results/{wildcards.sample}/variants

        zcat {input.mpileup} | awk -F'\t' '
        BEGIN {{
            OFS   = "\t"
            trim  = {TRIM_BP}
            maxNM = {MAX_NM}
            maxTL = {MAX_TLEN}
            maxAF = {MAX_AF_GERMLINE}

            for (i = 0; i <= 93; i++)
                phred[sprintf("%c", i + 33)] = i

            print "CHR","POS","REF","ALT","DEPTH","ALT_COUNT","VAF",\
                  "BQ","MQ","POSITION","TLEN","NM","QNAME"
        }}

        {{
            chr = $1
            if (chr !~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/) next

            pos   = $2
            ref   = toupper($3)
            depth = $4
            if (depth == 0) next

            split($5,  base_array,  "")
            split($6,  bq_array,    "")
            split($7,  mq_array,    "")
            split($8,  bp_array,    ",")
            split($9,  qname_array, ",")
            split($11, nm_array,    ",")
            split($12, tlen_array,  ",")

            delete count
            delete alt_bq
            delete alt_mq
            delete alt_bp
            delete alt_tlen
            delete alt_nm
            delete alt_qname

            n = length(base_array)
            for (i = 1; i <= n; i++) {{

                # ── Rognage de position (deux extrémités) ──
                bp  = bp_array[i]   + 0
                tl  = tlen_array[i] + 0
                if (bp <= trim)      continue
                if (bp > tl - trim)  continue

                # ── Filtre taille cfDNA ──
                if (tl > maxTL) continue

                # ── Filtre distance d'édition ──
                nm = nm_array[i] + 0
                if (nm > maxNM)  continue

                b = toupper(base_array[i])
                if (b !~ /[ACGT]/) continue

                bq_val = phred[bq_array[i]]
                mq_val = phred[mq_array[i]]

                count[b]++
                alt_bq[b]    = (alt_bq[b]    == "") ? bq_val        : alt_bq[b]    "," bq_val
                alt_mq[b]    = (alt_mq[b]    == "") ? mq_val        : alt_mq[b]    "," mq_val
                alt_bp[b]    = (alt_bp[b]    == "") ? bp            : alt_bp[b]    "," bp
                alt_tlen[b]  = (alt_tlen[b]  == "") ? tl            : alt_tlen[b]  "," tl
                alt_nm[b]    = (alt_nm[b]    == "") ? nm            : alt_nm[b]    "," nm
                alt_qname[b] = (alt_qname[b] == "") ? qname_array[i]: alt_qname[b] "," qname_array[i]
            }}

            for (alt in count) {{
                if (alt == ref) continue

                alt_count = count[alt]
                vaf       = alt_count / depth

                # ── Filtre AF (exclusion germinal) ──
                if (vaf > maxAF) continue

                # Pas de validation /A /B — SSC est simple-brin par construction

                print chr, pos, ref, alt, depth, alt_count, vaf,\
                      alt_bq[alt], alt_mq[alt], alt_bp[alt],\
                      alt_tlen[alt], alt_nm[alt], alt_qname[alt]
            }}
        }}' > {output.snvs} \
        2> {log}
        """
