############################################
# rules/dcs.smk
# Étapes spécifiques au consensus duplex (DCS)
#
# Pipeline DCS :
#   grouped.bam
#       │
#       ▼  CallDuplexConsensusReads --min-reads 2 1 1
#   umi_dcs/{sample}_dcs.bam
#       │
#       ▼  FilterConsensusReads (+ --require-single-strand-agreement)
#   umi_dcs/{sample}_dcs.filtered.bam
#       │ (align.smk)
#       ▼  BWA-MEM + ZipperBams + sort
#   umi_dcs/{sample}_dcs.filtered.sorted.bam
#       │ (mpileup.smk)
#       ▼  mpileup → extract_snvs_dcs (ici)
#   variants/{sample}_dcs.snvs.vcf.gz
#       │ (variants.smk)
#       ▼  filter_blacklist → filter_gnomad → add_global_vaf → concat_snvs
#   variants/{sample}_dcs.snvs.filtered.vcf.gz
############################################

SAMPLES = [config["sample"]] if "sample" in config else config["samples"]
CHROMS  = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
REF     = config["ref"]
FGBIO   = config["fgbio_jar"]

# Constantes de filtrage
MIN_MAPQ        = config["min_mapq"]
MIN_BQ          = config["min_bq"]
MAX_NM          = config["MAX_NM"]
MIN_CM          = config["MIN_CM"]
MIN_AS          = config["MIN_AS"]
MIN_AS_XS       = config["MIN_AS_XS"]
TRIM_BP         = config["trim_bp"]
MAX_AF_GERMLINE = config["max_af_germline"]


# ══════════════════════════════════════════
# 1. Appel du consensus duplex (DCS)
#    --min-reads 2 1 1 = 2 reads au total, 1 minimum par brin
#    Les deux familles /A et /B sont combinées en un seul read DCS.
# ══════════════════════════════════════════

rule call_duplex_consensus:
    input:
        bam = "results/{sample}/umi/{sample}.grouped.bam"
    output:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.bam"
    threads: 4
    resources:
        mem_mb  = 32000,
        runtime = 360
    log: "results/{sample}/logs/call_duplex_consensus.log"
    shell:
        """
        module load java/21.0.1

        mkdir -p results/{wildcards.sample}/umi_dcs

        java -jar {FGBIO} \
            CallDuplexConsensusReads \
            --input     {input.bam} \
            --output    {output.bam} \
            --min-reads 2 1 1 \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# 2. Filtre des reads consensus DCS
#    --require-single-strand-agreement : les deux brins
#    doivent être d'accord sur chaque base du consensus.
# ══════════════════════════════════════════

rule filter_consensus_reads:
    input:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.bam",
        ref = REF
    output:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.filtered.bam"
    threads: 8
    resources:
        mem_mb  = 16000,
        runtime = 120
    log: "results/{sample}/logs/filter_consensus_reads.log"
    shell:
        """
        module load java/21.0.1
        export JAVA_TOOL_OPTIONS="-Xmx12g"

        java -jar {FGBIO} \
            FilterConsensusReads \
            --input                           {input.bam} \
            --output                          {output.bam} \
            --ref                             {input.ref} \
            --min-reads                       2 1 1 \
            --max-read-error-rate             0.025 \
            --max-base-error-rate             0.1 \
            --min-base-quality                30 \
            --min-mean-base-quality           30 \
            --max-no-calls                    0.1 \
            --require-single-strand-agreement true \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# 3. Filtrage BAM post-alignement (DCS)
#    Appliqué après BWA-MEM + ZipperBams.
#    Filtre au niveau du read sur :
#      NM  ≤ max_nm        (distance d'édition)
#      AS  ≥ min_as        (score d'alignement BWA)
#      XA  absent          (pas d'alignement alternatif BWA)
#      AS-XS ≥ min_as_xs  (unicité d'alignement)
# ══════════════════════════════════════════

rule filter_bam_dcs:
    input:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam",
        bai = "results/{sample}/umi_dcs/{sample}_dcs.filtered.sorted.bam.csi"
    output:
        bam = "results/{sample}/umi_dcs/{sample}_dcs.final.bam",
        bai = "results/{sample}/umi_dcs/{sample}_dcs.final.bam.csi"
    threads: config["threads_align"]
    resources:
        mem_mb  = 8000,
        runtime = 660
    log: "results/{sample}/logs/filter_bam_dcs.log"
    shell:
        """
        module load samtools

        {{
            echo "=== filter_bam_dcs : filtres appliqués ==="
            echo "Sample    : {wildcards.sample}"
            echo "Input BAM : {input.bam}"
            echo "Output BAM: {output.bam}"
            echo "MAX_NM    ≤ {MAX_NM}     (distance d'édition)"
            echo "MIN_AS    ≥ {MIN_AS}      (score d'alignement BWA, tag AS)"
            echo "MIN_AS_XS ≥ {MIN_AS_XS}  (diff AS-XS)"
            echo "NoXA        yes           (pas d'alignement alternatif BWA)"
            echo "=========================================="
        }} > {log}

        samtools view -h {input.bam} \
        | awk -F'\\t' '
            /^@/ {{ print; next }}
            {{
                nm = 0; as_val = 0; xs_val = -1; has_xa = 0

                for (i = 12; i <= NF; i++) {{
                    if ($i ~ /^NM:i:/) nm     = substr($i, 6) + 0
                    if ($i ~ /^AS:i:/) as_val = substr($i, 6) + 0
                    if ($i ~ /^XS:i:/) xs_val = substr($i, 6) + 0
                    if ($i ~ /^XA:Z:/) has_xa = 1
                }}

                if (has_xa)                                           next
                if (nm     > {MAX_NM})                                next
                if (as_val < {MIN_AS})                                next
                if (xs_val >= 0 && (as_val - xs_val) < {MIN_AS_XS})  next

                print
            }}' \
        | samtools view \
            -b \
            --threads {threads} \
            -o {output.bam} \
        2>&1 | tee -a {log}

        samtools index -c {output.bam} 2>> {log}
        """


# ══════════════════════════════════════════
# 4. Extraction des SNV DCS → VCF
#    Filtre sur la position dans le read (TRIM_BP).
#    Tous les champs DCS stockés en INFO.
# ══════════════════════════════════════════

rule extract_snvs_dcs:
    input:
        mpileup = "results/{sample}/pileup_dcs/per_chrom/{sample}_dcs.{chrom}.mpileup.gz"
    output:
        vcf = "results/{sample}/variants_dcs/per_chrom/{sample}_dcs.{chrom}.snvs.vcf.gz"
    threads: 1
    resources:
        mem_mb  = 8000,
        runtime = 180
    log: "results/{sample}/logs/extract_snvs_dcs.{chrom}.log"
    shell:
        """
        mkdir -p results/{wildcards.sample}/variants_dcs/per_chrom

        (
        echo "##fileformat=VCFv4.2"
        echo "##FILTER=<ID=PASS,Description=\"All filters passed\">"
        echo "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">"
        echo "##INFO=<ID=AC,Number=1,Type=Integer,Description=\"Alt allele count\">"
        echo "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Allele frequency (DCS)\">"
        echo "##INFO=<ID=BQ,Number=.,Type=String,Description=\"Base qualities of alt reads\">"
        echo "##INFO=<ID=MQ,Number=.,Type=String,Description=\"Mapping qualities of alt reads\">"
        echo "##INFO=<ID=PIR,Number=.,Type=String,Description=\"Position in read of alt reads\">"
        echo "##INFO=<ID=TLEN,Number=.,Type=String,Description=\"Template lengths of alt reads\">"
        echo "##INFO=<ID=NM,Number=.,Type=String,Description=\"Edit distances of alt reads\">"
        echo "##INFO=<ID=QNAME,Number=.,Type=String,Description=\"Read names of alt reads\">"
        echo "##contig=<ID={wildcards.chrom}>"
        echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"

        zcat {input.mpileup} | awk -F'\\t' '
        BEGIN {{
            OFS  = "\\t"
            trim = {TRIM_BP}
            for (i = 0; i <= 93; i++)
                phred[sprintf("%c", i + 33)] = i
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
            split($12, nm_array,    ",")
            split($13, tlen_array,  ",")

            delete count
            delete alt_bq; delete alt_mq; delete alt_bp
            delete alt_tlen; delete alt_nm; delete alt_qname

            n = length(base_array)
            for (i = 1; i <= n; i++) {{
                bp = bp_array[i]   + 0
                tl = tlen_array[i] + 0
                if (bp <= trim)     continue
                if (bp > tl - trim) continue

                b = toupper(base_array[i])
                if (b !~ /[ACGT]/) continue

                count[b]++
                alt_bq[b]    = (alt_bq[b]    == "") ? phred[bq_array[i]] : alt_bq[b]    "," phred[bq_array[i]]
                alt_mq[b]    = (alt_mq[b]    == "") ? phred[mq_array[i]] : alt_mq[b]    "," phred[mq_array[i]]
                alt_bp[b]    = (alt_bp[b]    == "") ? bp                 : alt_bp[b]    "," bp
                alt_tlen[b]  = (alt_tlen[b]  == "") ? tl                 : alt_tlen[b]  "," tl
                alt_nm[b]    = (alt_nm[b]    == "") ? nm_array[i]        : alt_nm[b]    "," nm_array[i]
                alt_qname[b] = (alt_qname[b] == "") ? qname_array[i]     : alt_qname[b] "," qname_array[i]
            }}

            for (alt in count) {{
                if (alt == ref) continue
                ac  = count[alt]
                vaf = ac / depth
                info = "DP=" depth ";AC=" ac ";AF=" vaf \
                       ";BQ=" alt_bq[alt] \
                       ";MQ=" alt_mq[alt] \
                       ";PIR=" alt_bp[alt] \
                       ";TLEN=" alt_tlen[alt] \
                       ";NM=" alt_nm[alt] \
                       ";QNAME=" alt_qname[alt]
                printf "%s\t%s\t.\t%s\t%s\t.\tPASS\t%s\n", chr, pos, ref, alt, info
            }}
        }}'
        ) | bgzip > {output.vcf} 2>> {log}

        tabix {output.vcf} 2>> {log}

        echo "Variants extraits : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """


# ══════════════════════════════════════════
# 5. Filtre blacklist
# ══════════════════════════════════════════

rule filter_blacklist:
    input:
        vcf       = "results/{sample}/variants_dcs/per_chrom/{sample}_dcs.{chrom}.snvs.vcf.gz",
        blacklist = config["blacklist_bed"]
    output:
        vcf = "results/{sample}/variants_dcs/blacklist/per_chrom/{sample}_dcs.{chrom}.snvs.blacklist_filtered.vcf.gz"
    resources:
        mem_mb  = 4000,
        runtime = 30
    log: "results/{sample}/logs/filter_blacklist.{chrom}.log"
    shell:
        """
        module load bedtools bcftools

        HEADER=$(mktemp /tmp/{wildcards.sample}_{wildcards.chrom}_bl_header_XXXXXX.vcf)
        bcftools view -h {input.vcf} > "$HEADER"

        bcftools view -H {input.vcf} \
        | awk 'BEGIN{{OFS="\\t"}} {{print $1, $2-1, $2, $0}}' \
        | bedtools intersect -v -a stdin -b {input.blacklist} \
        | cut -f4- \
        | cat "$HEADER" - \
        | bgzip > {output.vcf} 2> {log}

        tabix {output.vcf} 2>> {log}
        rm -f "$HEADER"

        echo "Variants après blacklist : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """


# ══════════════════════════════════════════
# 6. Filtre gnomAD
#    Exclut les variants avec AF gnomAD >= 1e-5
#    Ajoute GNOMAD_AF en INFO
# ══════════════════════════════════════════

rule filter_gnomad:
    input:
        vcf    = "results/{sample}/variants_dcs/blacklist/per_chrom/{sample}_dcs.{chrom}.snvs.blacklist_filtered.vcf.gz",
        gnomad = "/home/elenaf/links/projects/def-acheng/resources/hg38/gnomad/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
    output:
        vcf = "results/{sample}/variants_dcs/gnomad/per_chrom/{sample}_dcs.{chrom}.snvs.gnomad_filtered.vcf.gz"
    resources:
        mem_mb  = 8000,
        runtime = 120
    log: "results/{sample}/logs/filter_gnomad.{chrom}.log"
    shell:
        """
        module load bcftools

        mkdir -p results/{wildcards.sample}/variants_dcs/gnomad/per_chrom

        GNOMAD_AF=$(mktemp /tmp/{wildcards.sample}_{wildcards.chrom}_gnomad_af_XXXXXX.tsv)
        HEADER=$(mktemp /tmp/{wildcards.sample}_{wildcards.chrom}_gnomad_header_XXXXXX.txt)

        # Extraire les positions du VCF
        regions=$(bcftools view -H {input.vcf} | awk '{{print $1"\\t"($2-1)"\\t"$2}}')

        if [ -z "$regions" ]; then
            bcftools view -h {input.vcf} | bgzip > {output.vcf}
            tabix {output.vcf}
        else
            echo "$regions" | bcftools query \
                -R /dev/stdin \
                -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%AF\\n' \
                {input.gnomad} \
            > "$GNOMAD_AF" 2>> {log}

            # Construire le header avec le nouveau tag
            bcftools view -h {input.vcf} | grep -v "^#CHROM" > "$HEADER"
            echo '##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description="gnomAD v4.1 allele frequency">' >> "$HEADER"

            bcftools view -H {input.vcf} \
            | awk -F'\\t' '
            BEGIN {{ OFS="\\t" }}
            NR==FNR {{
                if ($5 != ".") {{
                    n = split($5, afs, ",")
                    max_af = 0
                    for (i=1; i<=n; i++) if (afs[i]+0 > max_af) max_af = afs[i]+0
                    key = $1"_"$2"_"$3"_"$4
                    if (!(key in gnomad) || max_af > gnomad[key])
                        gnomad[key] = max_af
                }}
                next
            }}
            {{
                key = $1"_"$2"_"$3"_"$4
                if (key in gnomad && gnomad[key] >= 1e-5) next
                af_tag = (key in gnomad) ? ";GNOMAD_AF=" gnomad[key] : ";GNOMAD_AF=0"
                $8 = $8 af_tag
                print
            }}
            ' "$GNOMAD_AF" - \
            | cat "$HEADER" <(bcftools view -h {input.vcf} | grep "^#CHROM") - \
            | bgzip > {output.vcf} 2>> {log}

            tabix {output.vcf} 2>> {log}
        fi

        rm -f "$GNOMAD_AF" "$HEADER"
        echo "Variants après filtre gnomAD : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """


# ══════════════════════════════════════════
# 7. Ajout VAF global + filtre germinal
#    VAF global = $NF du mpileup (déjà calculé)
#    Filtre : exclut si VAF_global == 0 ou >= max_af_germline
#    Ajoute AF_GLOBAL en INFO
# ══════════════════════════════════════════

rule add_global_vaf:
    input:
        vcf            = "results/{sample}/variants_dcs/gnomad/per_chrom/{sample}_dcs.{chrom}.snvs.gnomad_filtered.vcf.gz",
        mpileup_global = "results/{sample}/pileup/per_chrom/{sample}.{chrom}.mpileup.gz"
    output:
        vcf = "results/{sample}/variants_dcs/af_germline/per_chrom/{sample}_dcs.{chrom}.snvs.filtered.vcf.gz"
    resources:
        mem_mb  = 32000,
        runtime = 180
    log: "results/{sample}/logs/add_global_vaf.{chrom}.log"
    shell:
        """
        mkdir -p results/{wildcards.sample}/variants_dcs/af_germline/per_chrom

        POSFILE=$(mktemp /tmp/{wildcards.sample}_{wildcards.chrom}_pos_XXXXXX.tsv)
        HEADER=$(mktemp /tmp/{wildcards.sample}_{wildcards.chrom}_afg_header_XXXXXX.txt)

        # Extraire chrom_pos depuis le VCF
        bcftools view -H {input.vcf} \
        | awk -F'\\t' '{{print $1"_"$2}}' \
        | sort -u > "$POSFILE"

        # Lire VAF global ($NF) directement depuis le mpileup
        zcat {input.mpileup_global} \
        | awk -F'\\t' -v posfile="$POSFILE" '
            BEGIN {{
                while ((getline line < posfile) > 0)
                    pos[line] = 1
            }}
            {{
                key = $1"_"$2
                if (key in pos)
                    printf "%s\\t%s\\n", key, $NF
            }}
        ' > "$POSFILE.vaf"

        # Header avec nouveau tag
        bcftools view -h {input.vcf} | grep -v "^#CHROM" > "$HEADER"
        echo '##INFO=<ID=AF_GLOBAL,Number=1,Type=Float,Description="Allele frequency in global (non-DCS) pileup">' \
        >> "$HEADER"

        # Joindre, filtrer germinal, annoter
        bcftools view -H {input.vcf} \
        | awk -F'\\t' -v max_af={MAX_AF_GERMLINE} '
        BEGIN {{ OFS="\\t" }}
        NR==FNR {{
            vaf_global[$1] = $2
            next
        }}
        {{
            key = $1"_"$2
            vaf_g = (key in vaf_global) ? vaf_global[key] : "NA"
            if (vaf_g == "NA" || vaf_g+0 == 0 || vaf_g+0 >= max_af) next
            $8 = $8 ";AF_GLOBAL=" vaf_g
            print
        }}
        ' "$POSFILE.vaf" - \
        | cat "$HEADER" <(bcftools view -h {input.vcf} | grep "^#CHROM") - \
        | bgzip > {output.vcf} 2> {log}

        tabix {output.vcf} 2>> {log}
        rm -f "$POSFILE" "$POSFILE.vaf" "$HEADER"

        echo "Variants après filtre VAF_global : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """


# ══════════════════════════════════════════
# 8. Concaténation VCF tous chromosomes
# ══════════════════════════════════════════

rule concat_snvs:
    input:
        chroms = expand(
            "results/{{sample}}/variants_dcs/af_germline/per_chrom/{{sample}}_dcs.{chrom}.snvs.filtered.vcf.gz",
            chrom=CHROMS
        )
    output:
        vcf = "results/{sample}/variants_dcs/{sample}_dcs.snvs.filtered.vcf.gz",
        tbi = "results/{sample}/variants_dcs/{sample}_dcs.snvs.filtered.vcf.gz.tbi"
    resources:
        mem_mb  = 32000,
        runtime = 30
    log: "results/{sample}/logs/concat_snvs.log"
    shell:
        """
        module load bcftools

        bcftools concat \
            --allow-overlaps \
            -O z \
            -o {output.vcf} \
            {input.chroms} 2> {log}

        tabix {output.vcf} 2>> {log}

        echo "Total variants : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """