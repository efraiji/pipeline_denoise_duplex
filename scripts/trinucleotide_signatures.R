## ============================================================
## scripts/trinucleotide_signatures.R
##
## Déconvolution des signatures mutationnelles à partir de la
## matrice 96 trinucléotides (produite par mutational_matrix.R
## via MutationalPatterns).
##
## Entrée :  matrice 96 trinucléotides TSV
##           (96 lignes × 1 colonne, rownames en format A[C>A]A)
## Sortie :  table de fréquences trinucléotidiques TSV
##           + barplot PDF
##
## Pipeline : denoise_duplex
##
## Dépendances :
##   deconstructSigs, ggplot2, stringr
## ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(stringr)
  library(deconstructSigs)
})

## ── Arguments ────────────────────────────────────────────────
args       <- commandArgs(trailingOnly = TRUE)
input_mat  <- args[1]   # matrice 96 trinucléotides TSV
sample_id  <- args[2]   # identifiant de l'échantillon
sigs_arg   <- args[3]   # signatures à fitter, séparées par virgules
output_tsv <- args[4]   # table fréquences TSV
output_pdf <- args[5]   # barplot PDF

signatures_to_fit <- strsplit(sigs_arg, ",")[[1]]

trinuc_order_path <- "ressources/trinuc_order.txt"
sig_ref_path      <- "ressources/COSMIC_Human_SBS-96_GRCh38_v3.6.tsv"

## ── Ordre SigProfiler (96 contextes) ─────────────────────────
if (!file.exists(trinuc_order_path)) {
  stop("Fichier d'ordre SigProfiler introuvable : ", trinuc_order_path)
}
sigprofiler_order <- readLines(trinuc_order_path)
sigprofiler_order <- sigprofiler_order[nchar(trimws(sigprofiler_order)) > 0]
cat("Ordre SigProfiler charge :", length(sigprofiler_order), "contextes\n")

## ── Chargement de la matrice cfDNA ───────────────────────────
cat("Chargement de la matrice depuis :", input_mat, "\n")
mut_mat <- read.table(
  input_mat,
  sep         = "\t",
  header      = TRUE,
  row.names   = 1,
  check.names = FALSE
)

## deconstructSigs attend : lignes = echantillons, colonnes = contextes
sigs_input <- as.data.frame(t(mut_mat))
rownames(sigs_input) <- sample_id

total_count <- sum(sigs_input)
cat("Nombre total de mutations :", total_count, "\n")

if (total_count < 10) {
  warning("Tres peu de variants (", total_count,
          ") - la deconvolution des signatures peut etre peu fiable")
}

## ── Signatures de référence COSMIC ───────────────────────────
if (!file.exists(sig_ref_path)) {
  stop("Fichier COSMIC introuvable : ", sig_ref_path)
}

## sig_ref_raw : lignes = trinucleotides, colonnes = signatures
sig_ref_raw <- read.table(
  sig_ref_path,
  sep         = "\t",
  header      = TRUE,
  row.names   = 1,
  check.names = FALSE
)
## deconstructSigs attend : lignes = signatures, colonnes = contextes
sig_ref <- as.data.frame(t(sig_ref_raw))
cat("Signatures COSMIC v3.6 GRCh38 chargees :", nrow(sig_ref), "signatures\n")

## ── Alignement des contextes (SigProfiler ∩ COSMIC ∩ cfDNA) ──
missing_ctx <- setdiff(sigprofiler_order, colnames(sig_ref))
if (length(missing_ctx) > 0) {
  cat("ATTENTION : contextes manquants dans COSMIC v3.6 :",
      paste(missing_ctx, collapse = ", "), "\n")
}

common_ctx <- intersect(sigprofiler_order, colnames(sig_ref))
common_ctx <- intersect(common_ctx,        colnames(sigs_input))
sig_ref    <- sig_ref[,    common_ctx, drop = FALSE]
sigs_input <- sigs_input[, common_ctx, drop = FALSE]
cat("Contextes alignes :", length(common_ctx), "/ 96\n")

## ── Restriction aux signatures demandées ─────────────────────
available_sigs <- intersect(signatures_to_fit, rownames(sig_ref))
if (length(available_sigs) == 0) {
  cat("ATTENTION : aucune des signatures demandees trouvee.\n")
  cat("Signatures disponibles :",
      paste(head(rownames(sig_ref), 10), collapse = ", "), "...\n")
  available_sigs <- rownames(sig_ref)
}
cat("Deconvolution sur :", paste(available_sigs, collapse = ", "), "\n")

## ── Déconvolution ────────────────────────────────────────────
fit_result <- whichSignatures(
  tumor.ref        = sigs_input,
  sample.id        = sample_id,
  signatures.ref   = sig_ref[available_sigs, , drop = FALSE],
  contexts.needed  = TRUE,
  signature.cutoff = 0
)

## ── Table de fréquences trinucléotidiques ────────────────────
triN_freqs <- data.frame(t(fit_result$tumor))
colnames(triN_freqs) <- "frequency"

triN_freqs$sample_id   <- sample_id
triN_freqs$total_count <- total_count
triN_freqs$count       <- round(total_count * triN_freqs$frequency)

## rownames : A[C>A]A  →  triN = "ACA", variant = "C>A"
triN_freqs$triN    <- paste0(
  str_sub(rownames(triN_freqs), 1, 1),
  str_sub(rownames(triN_freqs), 3, 3),
  str_sub(rownames(triN_freqs), 7, 7)
)
triN_freqs$variant <- str_sub(rownames(triN_freqs), 3, 5)

triN_freqs <- triN_freqs[, c("sample_id", "triN", "variant",
                              "frequency", "total_count", "count")]

## ── Contributions des signatures ─────────────────────────────
sig_weights <- data.frame(
  sample_id = sample_id,
  signature = names(fit_result$weights),
  weight    = as.numeric(fit_result$weights),
  stringsAsFactors = FALSE
)
sig_weights <- sig_weights[order(-sig_weights$weight), ]
cat("\nContributions des signatures :\n")
print(sig_weights[sig_weights$weight > 0.01, ])

## ── Écriture du TSV ──────────────────────────────────────────
write.table(triN_freqs, output_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE)
cat("Frequences trinucleotidiques ecrites dans :", output_tsv, "\n")

## ── Barplot PDF ───────────────────────────────────────────────
triN_freqs$triN_var <- paste0(
  str_sub(triN_freqs$triN, 1, 1), "[",
  triN_freqs$variant, "]",
  str_sub(triN_freqs$triN, 3, 3)
)

variant_colors <- c(
  "C>A" = "#45BEEE",
  "C>G" = "#000000",
  "C>T" = "#E42D26",
  "T>A" = "#CDC9CA",
  "T>C" = "#A2CD61",
  "T>G" = "#EDC6C5"
)

## Forcer l'ordre SigProfiler sur l'axe x
triN_freqs$triN_var <- factor(triN_freqs$triN_var, levels = sigprofiler_order)

pdf(output_pdf, height = 3, width = 8)
print(
  ggplot(triN_freqs) +
    geom_col(aes(x = triN_var, y = frequency, fill = variant)) +
    scale_fill_manual(values = variant_colors, name = "Substitution") +
    theme_bw() +
    labs(
      title = paste("Profil trinucleotidique -", sample_id),
      x     = "Contexte trinucleotidique",
      y     = "Frequence"
    ) +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid   = element_blank()
    )
)

sig_label <- paste(
  sig_weights$signature[sig_weights$weight > 0.05],
  round(sig_weights$weight[sig_weights$weight > 0.05], 2),
  sep = "=", collapse = "  "
)
if (nchar(sig_label) > 0) {
  grid::grid.text(
    sig_label,
    x  = 0.5,
    y  = 0.97,
    gp = grid::gpar(fontsize = 8, col = "gray40")
  )
}

dev.off()
cat("Graphique ecrit dans :", output_pdf, "\n")
