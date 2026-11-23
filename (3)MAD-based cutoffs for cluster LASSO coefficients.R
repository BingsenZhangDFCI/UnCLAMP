## MAD-based cutoffs for cluster LASSO coefficients
# Input (.xlsx): col A = protein_cluster label. col B = peak coefficient
# Output:PNG showing distribution and cutoff. Table flagged. 

input_file  <- "D:/Rtemp/MADCutoffOnly/ALLpeakCoeff.xlsx"
plot_file   <- "D:/Rtemp/MADCutoffOnly/coefficient_cutoffs.png"
output_file <- "D:/Rtemp/MADCutoffOnly/cluster_coef_flagged.xlsx"
mad_k       <- 3  # MAD method: median +/- mad_k * MAD

for (p in c("readxl", "writexl"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(readxl); library(writexl)

df  <- readxl::read_excel(input_file, col_names = TRUE, .name_repair = "minimal")
lab <- as.character(df[[1]])
v   <- suppressWarnings(as.numeric(df[[2]]))

# MAD cutoffs
med <- median(v, na.rm = TRUE)
md  <- mad(v, na.rm = TRUE)
pos_mad <- med + mad_k * md
neg_mad <- med - mad_k * md

# plot
sv <- sort(v)
png(plot_file, width = 1000, height = 850, res = 130)
plot(seq_along(sv), sv, pch = 16, cex = 0.3, col = "#9DB4C0",
     xlab = "cluster rank", ylab = "mean LASSO coefficient",
     main = "Cluster coefficient distribution with MAD cutoffs")
abline(h = 0, col = "grey70", lwd = 0.6)
abline(h = c(pos_mad, neg_mad), col = "#E0A458", lty = 2, lwd = 1.3)
legend("topleft", bty = "n", lty = 2, col = "#E0A458",
       legend = sprintf("median +/- %g*MAD", mad_k))
dev.off()

# table
flag <- function(hi, lo) ifelse(v >= hi, "high", ifelse(v <= lo, "low", "-"))
out <- data.frame(
  protein_cluster = lab,
  coefficient     = v,
  mad             = flag(pos_mad, neg_mad),
  check.names = FALSE, stringsAsFactors = FALSE
)
writexl::write_xlsx(out, output_file)

# report
message("MAD cutoffs (upper / lower):")
message(sprintf("median +/- %g*MAD: %.3f / %.3f -> %d high, %d low",
                mad_k, pos_mad, neg_mad,
                sum(v >= pos_mad, na.rm = TRUE),
                sum(v <= neg_mad, na.rm = TRUE)))
message("Plot: ", plot_file, "   Table: ", output_file)
