## ============================================================
## scripts/mutational_matrix.R
##
## Génération de la matrice de mutations 96 trinucléotides
## avec MutationalPatterns pour les variants cfDNA duplexes
##
## Entrée :  TSV de SNVs non-germinaux filtrés
## Sortie :  matrice 96 trinucléotides TSV
##
## Pipeline : denoise_duplex
##
## Dépendances :
##   MutationalPatterns, BSgenome.Hsapiens.UCSC.hg38,
##   readr, GenomicRanges
## ============================================================

suppressPackageStartupMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(MutationalPatterns)
  library(readr)
  library(GenomicRanges)
})

## ── Arguments ────────────────────────────────────────────────
args        <- commandArgs(trailingOnly = TRUE)
input_file  <- args[1]   # TSV SNVs non-germinaux
sample_id   <- args[2]   # identifiant de l'échantillon
output_txt  <- args[3]   # chemin de sortie de la matrice TSV

## ── Chargement des données ───────────────────────────────────
cat("Chargement des variants depuis :", input_file, "\n")
snvs <- read_tsv(input_file, col_types = cols(
  CHR = col_character(),
  POS = col_integer(),
  REF = col_character(),
  ALT = col_character()
))

cat("Nombre total de variants :", nrow(snvs), "\n")

## ── Vérification des colonnes requises ───────────────────────
required_cols <- c("CHR", "POS", "REF", "ALT")
missing <- setdiff(required_cols, colnames(snvs))
if (length(missing) > 0) {
  stop("Colonnes manquantes : ", paste(missing, collapse = ", "))
}

## ── Création de l'objet GRanges ──────────────────────────────
gr <- GRanges(
  seqnames = snvs$CHR,
  ranges   = IRanges(start = snvs$POS, end = snvs$POS),
  ref      = snvs$REF,
  alt      = snvs$ALT
)
genome(gr) <- "hg38"

## ── Génération de la matrice 96 ──────────────────────────────
cat("Génération de la matrice 96 trinucléotides...\n")
mut_mat <- mut_matrix(
  vcf_list   = list(gr),
  ref_genome = BSgenome.Hsapiens.UCSC.hg38
)

## Renommer la colonne avec l'identifiant de l'échantillon
colnames(mut_mat) <- sample_id

cat("Dimensions de la matrice :", nrow(mut_mat), "x", ncol(mut_mat), "\n")

## ── Sauvegarde de la matrice ─────────────────────────────────
write.table(mut_mat, output_txt, sep = "\t", quote = FALSE,
            row.names = TRUE, col.names = NA)
cat("Matrice sauvegardée dans :", output_txt, "\n")