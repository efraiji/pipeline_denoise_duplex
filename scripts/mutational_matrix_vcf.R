## ============================================================
## scripts/mutational_matrix.R
## ============================================================

suppressPackageStartupMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(MutationalPatterns)
  library(readr)
  library(GenomicRanges)
  library(Biostrings)
})

## ── Arguments ────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage : Rscript mutational_matrix_vcf.R <input.vcf.gz|input.tsv> <sample_id> <output.tsv>")
}

input_file <- args[1]
sample_id  <- args[2]
output_txt <- args[3]

cat("Input  :", input_file, "\n")
cat("Sample :", sample_id,  "\n")
cat("Output :", output_txt, "\n")

if (!file.exists(input_file)) stop("Fichier introuvable : ", input_file)

## ── Détection du format ──────────────────────────────────────
ext <- tolower(tools::file_ext(input_file))
if (ext == "gz") {
  ext <- tolower(tools::file_ext(sub("\\.gz$", "", input_file)))
}
cat("Format détecté :", ext, "\n")

## ── Chargement ───────────────────────────────────────────────
if (ext == "vcf") {

  cat("Chargement VCF...\n")
  gr_list <- read_vcfs_as_granges(
    vcf_files    = input_file,
    sample_names = sample_id,
    genome       = "hg38",
    type         = "snv",
    predefined_dbs_mbs = TRUE

  )

} else if (ext %in% c("tsv", "txt")) {

  cat("Chargement TSV...\n")
  snvs <- read_tsv(input_file, col_types = cols(
    CHR = col_character(),
    POS = col_integer(),
    REF = col_character(),
    ALT = col_character()
  ))

  required_cols <- c("CHR", "POS", "REF", "ALT")
  missing <- setdiff(required_cols, colnames(snvs))
  if (length(missing) > 0) {
    stop("Colonnes manquantes : ", paste(missing, collapse = ", "))
  }

  # Filtre SNVs uniquement
  snvs <- snvs[nchar(snvs$REF) == 1 & nchar(snvs$ALT) == 1, ]
  cat("SNVs après filtrage indels :", nrow(snvs), "\n")

  if (nrow(snvs) == 0) stop("Aucun SNV après filtrage")

  # Normalisation chr
  if (!grepl("^chr", snvs$CHR[1])) {
    snvs$CHR <- paste0("chr", snvs$CHR)
  }

  gr <- GRanges(
    seqnames = snvs$CHR,
    ranges   = IRanges(start = snvs$POS, end = snvs$POS)
  )
  mcols(gr)$REF <- DNAStringSet(snvs$REF)
  mcols(gr)$ALT <- DNAStringSetList(as.list(snvs$ALT))
  genome(gr)    <- "hg38"
  gr_list       <- list(gr)

} else {
  stop("Format non supporté : ", ext, " — utilise .vcf, .vcf.gz, ou .tsv")
}

## ── Génération de la matrice 96 ──────────────────────────────
cat("Génération de la matrice 96 trinucléotides...\n")
mut_mat <- mut_matrix(
  vcf_list   = gr_list,
  ref_genome = BSgenome.Hsapiens.UCSC.hg38
)

if (sum(mut_mat) == 0) stop("Matrice vide — vérifier chromosomes et REF/ALT")

colnames(mut_mat) <- sample_id
cat("Dimensions :", nrow(mut_mat), "x", ncol(mut_mat), "\n")

## ── Création du dossier de sortie si nécessaire ──────────────
out_dir <- dirname(output_txt)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## ── Sauvegarde ───────────────────────────────────────────────
write.table(mut_mat, file = output_txt, sep = "\t", quote = FALSE,
            row.names = TRUE, col.names = NA)
cat("Matrice sauvegardée dans :", output_txt, "\n")