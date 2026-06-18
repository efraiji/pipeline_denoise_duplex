############################################
# rules/signatures.smk
# Calcul des fréquences trinucléotidiques
# + déconvolution des signatures mutationnelles
# Utilise MutationalPatterns + deconstructSigs (R)
############################################


# ══════════════════════════════════════════
# 10a. Construction de la matrice 96 trinucléotides
#      MutationalPatterns extrait le contexte
#      trinucléotidique de chaque SNV depuis hg38
# ══════════════════════════════════════════

rule build_mutational_matrix:
    input:
        vcf = "results/{sample}/variants_dcs/{sample}_dcs.snvs.filtered.vcf.gz",
        tbi = "results/{sample}/variants_dcs/{sample}_dcs.snvs.filtered.vcf.gz.tbi"
    output:
        matrix = "results/{sample}/signatures/{sample}.mut_matrix.tsv"
    threads: 1
    resources:
        mem_mb  = 16000,
        runtime = 60
    params:
        sample_id = "{sample}"
    log: "results/{sample}/logs/build_mutational_matrix.log"
    shell:
        """
        module load r

        mkdir -p results/{wildcards.sample}/signatures

        Rscript scripts/mutational_matrix.R \
            {input.vcf} \
            {params.sample_id} \
            {output.matrix} \
        2>&1 | tee {log}
        """


# ══════════════════════════════════════════
# 10b. Déconvolution des signatures mutationnelles
#      Entrée : matrice 96 trinucléotides
#      Signatures ORL : SBS2/SBS13 (APOBEC)
#                       SBS4 (tabac)
#                       SBS7a/SBS7b (UV)
# ══════════════════════════════════════════

rule trinucleotide_signatures:
    input:
        matrix = "results/{sample}/signatures/{sample}.mut_matrix.tsv"
    output:
        txt = "results/{sample}/signatures/{sample}.trinucleotides.txt",
        pdf = "results/{sample}/signatures/{sample}.trinucleotides.pdf"
    threads: 1
    resources:
        mem_mb  = 32000,
        runtime = 60
    params:
        signatures = ",".join(config["signatures"]),
        sample_id  = "{sample}"
    log: "results/{sample}/logs/trinucleotide_signatures.log"
    shell:
        """
        module load r

        Rscript scripts/trinucleotide_signatures.R \
            {input.matrix} \
            {params.sample_id} \
            {params.signatures} \
            {output.txt} \
            {output.pdf} \
        2>&1 | tee {log}
        """

# ══════════════════════════════════════════
# 10c. Similarité cosinus cfDNA DCS vs tumeur
#      Entrée : matrice DCS + matrice tumeur appariée
#      Sortie : score cosinus TSV + barplots PDF
# ══════════════════════════════════════════

rule cosine_similarity:
    input:
        cfdna = "results/{sample}/signatures/{sample}.mut_matrix.tsv",
        # tumor = "results/{sample}/signatures/moh7_ds_SBS96_cosmic.tsv"
        # tumor = lambda wc: config["tumor_matrices"][wc.sample]
        sbs4 = "results/mut_profils/sbs4_cosmic.txt",
        sbs2  = "results/mut_profils/sbs2_cosmic.txt",
        sbs13 = "results/mut_profils/sbs13_cosmic.txt"
    output:
        tsv = "results/{sample}/signatures/{sample}.cosine_similarity.tsv",
        pdf = "results/{sample}/signatures/{sample}.cosine_similarity.pdf"
    threads: 1
    resources:
        mem_mb  = 8000,
        runtime = 20
    params:
        sample_id = "{sample}"
    log: "results/{sample}/logs/cosine_similarity.log"
    shell:
        """
        python scripts/cosine_similarity.py \
            {input.cfdna} \
            {input.sbs4} \
            {input.sbs2} \
            {input.sbs13} \
            {params.sample_id} \
            {output.tsv} \
            {output.pdf} \
        2>&1 | tee {log}
        """        
