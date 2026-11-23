## Merge N_eff for each tissue

file_pos    <- "D:/Rtemp/inverseSimpson/output/protein_specificity_LIVERpos(all).xlsx"
file_neg    <- "D:/Rtemp/inverseSimpson/output/protein_specificity_LIVERneg(all).xlsx"
output_file <- "D:/Rtemp/forCombineNeff_all/protein_specificity_LIVERallcombined.xlsx"

for (p in c("readxl", "writexl"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(readxl); library(writexl)

read_spec <- function(f, suffix) {
  d <- readxl::read_excel(f, .name_repair = "minimal")
  need <- c("protein", "n_clusters", "top1_share", "N_eff")
  if (!all(need %in% names(d))) stop('"', f, '" must contain: ', paste(need, collapse = ", "))
  d <- data.frame(protein    = trimws(as.character(d$protein)),
                  n_clusters = suppressWarnings(as.numeric(d$n_clusters)),
                  top1_share = suppressWarnings(as.numeric(d$top1_share)),
                  N_eff      = suppressWarnings(as.numeric(d$N_eff)),
                  stringsAsFactors = FALSE)
  d <- d[!is.na(d$protein) & nzchar(d$protein) & !duplicated(d$protein), ]
  names(d)[-1] <- paste0(names(d)[-1], suffix)
  d
}

pos <- read_spec(file_pos, "_pos")
neg <- read_spec(file_neg, "_neg")

m <- merge(pos, neg, by = "protein", all = TRUE)
m$N_eff_average <- round(rowMeans(as.matrix(m[, c("N_eff_pos", "N_eff_neg")]), na.rm = TRUE), 3)

# which ionization mode(s) contributed to the average
m$modes_detected <- ifelse(!is.na(m$N_eff_pos) & !is.na(m$N_eff_neg), "both",
                           ifelse(!is.na(m$N_eff_pos), "pos_only", "neg_only"))

out <- m[, c("protein", "n_clusters_pos", "n_clusters_neg",
             "top1_share_pos", "top1_share_neg",
             "N_eff_pos", "N_eff_neg", "N_eff_average", "modes_detected")]
out <- out[order(out$N_eff_average), ]      # most specific first (optional)

writexl::write_xlsx(out, output_file)
message(sprintf("pos: %d proteins | neg: %d | combined (union): %d | in both: %d -> %s",
                nrow(pos), nrow(neg), nrow(out), sum(pos$protein %in% neg$protein), output_file))

# concordance between the two modes, for proteins scored in both
both <- out[out$modes_detected == "both", ]
if (nrow(both) > 1) {
  r <- cor(both$N_eff_pos, both$N_eff_neg, method = "spearman", use = "complete.obs")
  message(sprintf("N_eff pos vs neg, proteins in both modes: n = %d, Spearman rho = %.3f",
                  nrow(both), r))
}