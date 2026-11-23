## Predictor specificity by inverse Simpson index
# the "effective
# number of clusters" (N_eff):
#     p_i  = share_i / sum(share)        (shares -> fractions per protein)
#     N_eff = 1 / sum(p_i^2)
# Input (.xlsx): colA protein_cluster. colB % Sum coeff from all features of the protein's total.
# Output: per-protein table

input_file      <- "D:/Rtemp/inverseSimpson/per-clusterSHARE_LIVERpos.xlsx"
share_col       <- 2
cut_specific    <- 1.25
cut_nonspecific <- 2.5
plot_file       <- "D:/Rtemp/inverseSimpson/output/protein_specificity_LIVERpos(all).png"
output_file     <- "D:/Rtemp/inverseSimpson/output/protein_specificity_LIVERpos(all).xlsx"

for (p in c("readxl", "writexl"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(readxl); library(writexl)

df    <- readxl::read_excel(input_file, col_names = TRUE, .name_repair = "minimal")
lab   <- as.character(df[[1]])
share <- suppressWarnings(as.numeric(df[[share_col]]))
protein <- sub("_cluster[0-9]+$", "", lab)

# inverse Simpson
spl  <- split(share, protein)
neff <- sapply(spl, function(s) { p <- s / sum(s); 1 / sum(p^2) })
k    <- sapply(spl, length)
top1 <- sapply(spl, function(s) max(s) / sum(s) * 100)

res <- data.frame(
  protein     = names(neff),
  n_clusters  = as.integer(k),
  top1_share  = round(top1, 2),
  N_eff       = round(neff, 3),
  stringsAsFactors = FALSE
)
res$category <- ifelse(res$N_eff <  cut_specific,    "specific",
                       ifelse(res$N_eff >  cut_nonspecific, "nonspecific", "intermediate"))
res <- res[order(res$N_eff), ]
writexl::write_xlsx(res, output_file)

# report
message(sprintf("%d proteins scored.", nrow(res)))
print(table(res$category))
message("Table: ", output_file)