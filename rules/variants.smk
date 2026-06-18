############################################
# rules/variants.smk
############################################

TRIM_BP         = config["trim_bp"]
MIN_MAPQ        = config["min_mapq"]
MIN_BQ          = config["min_bq"]
MAX_NM          = config["MAX_NM"]
MAX_TLEN        = config["max_tlen"]
GNOMAD_VCF      = config["gnomad_vcf"]


def _germline_vcf_input(wildcards):
    if config.get("use_matched_normal", False):
        return f"results/{wildcards.sample}/variants_germline/{wildcards.sample}_germline.vcf.gz"
    return config["germline_vcf"]


# ══════════════════════════════════════════
# 7. Extraction variants germinaux → VCF
# ══════════════════════════════════════════

rule extract_snvs_germline:
    input:
        mpileup = "results/{sample}/pileup_germline/per_chrom/{sample}_germline.{chrom}.mpileup.gz"
    output:
        vcf = "results/{sample}/variants_germline/per_chrom/{sample}_germline.{chrom}.snvs.vcf.gz"
    threads: 1
    resources:
        mem_mb  = 8000,
        runtime = 180
    log: "results/{sample}/logs/extract_snvs_germline.{chrom}.log"
    shell:
        """
        mkdir -p results/{wildcards.sample}/variants_germline/per_chrom

        (
        echo "##fileformat=VCFv4.2"
        echo "##FILTER=<ID=PASS,Description=\"All filters passed\">"
        echo "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">"
        echo "##INFO=<ID=AC,Number=1,Type=Integer,Description=\"Alt allele count\">"
        echo "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Allele frequency\">"
        echo "##contig=<ID={wildcards.chrom}>"
        echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"

        zcat {input.mpileup} | awk -F'\\t' '
        BEGIN {{ OFS = "\\t" }}
        {{
            chr = $1
            if (chr !~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/) next

            pos   = $2
            ref   = toupper($3)
            depth = $4
            if (depth == 0) next

            split($5, base_array, "")
            delete count

            n = length(base_array)
            for (i = 1; i <= n; i++) {{
                b = toupper(base_array[i])
                if (b !~ /[ACGT]/) continue
                count[b]++
            }}

            for (alt in count) {{
                if (alt == ref) continue
                ac  = count[alt]
                vaf = ac / depth
                printf "%s\t%s\t.\t%s\t%s\t.\tPASS\tDP=%s;AC=%s;AF=%.6f\n", \
                    chr, pos, ref, alt, depth, ac, vaf
            }}
        }}'
        ) | bgzip > {output.vcf} 2>> {log}

        tabix {output.vcf} 2>> {log}

        echo "Total variants germline : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """


# ══════════════════════════════════════════
# 8. Concaténation VCF germinal
# ══════════════════════════════════════════

rule concat_snvs_germline:
    input:
        chroms = expand(
            "results/{{sample}}/variants_germline/per_chrom/{{sample}}_germline.{chrom}.snvs.vcf.gz",
            chrom=CHROMS,
        )
    output:
        vcf = "results/{sample}/variants_germline/{sample}_germline.vcf.gz"
    threads: 1
    resources:
        mem_mb  = 8000,
        runtime = 30
    log: "results/{sample}/logs/concat_snvs_germline.log"
    shell:
        """
        module load bcftools

        bcftools concat \
            --allow-overlaps \
            -O z \
            -o {output.vcf} \
            {input.chroms} 2> {log}

        tabix {output.vcf} 2>> {log}

        echo "Total variants germline : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """


# ══════════════════════════════════════════
# 9. Filtrage germinal — DCS
#    Exclut les variants présents dans le VCF germinal
#    (matched normal ou cohorte)
# ══════════════════════════════════════════

rule filter_germline_dcs:
    input:
        vcf      = "results/{sample}/variants_dcs/{sample}_dcs.snvs.filtered.vcf.gz",
        germline = _germline_vcf_input
    output:
        vcf = "results/{sample}/variants_dcs/{sample}_dcs.snvs.no_germline.vcf.gz"
    params:
        germline_mode = lambda wc: "matched_normal" if config.get("use_matched_normal", False) else "cohort"
    threads: 1
    resources:
        mem_mb  = 8000,
        runtime = 60
    log: "results/{sample}/logs/filter_germline_dcs.log"
    shell:
        """
        module load bcftools

        {{
            echo "=== filter_germline_dcs : VCF germinal utilisé ==="
            echo "Sample        : {wildcards.sample}"
            echo "Germline mode : {params.germline_mode}"
            echo "Germline VCF  : {input.germline}"
            echo "Input VCF     : {input.vcf}"
            echo "Output VCF    : {output.vcf}"
            echo "=================================================="
        }} > {log}

        bcftools isec \
            -C \
            -w 1 \
            -O z \
            -o {output.vcf} \
            {input.vcf} {input.germline} 2>> {log}

        tabix {output.vcf} 2>> {log}

        echo "Variants après filtre germinal : $(bcftools view -H {output.vcf} | wc -l)" >> {log}
        """