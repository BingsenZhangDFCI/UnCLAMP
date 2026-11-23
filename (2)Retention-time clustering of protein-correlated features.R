## Retention-time clustering of protein-correlated features
# Input(.xlsx): cell A1 - Identifier. row1 mass-feature names. cell A2 - RT. row2 retention time/min. Starting from row3 LASSO coefs one protein per row. 
# Output: same layout, but each cell is either zero or a cluster label "[Uniprot]_cluster01".

## settings
input_file  <- "D:/Rtemp/forClustering/LASSO_UniprotRT_BATpos.xlsx" 
output_file <- "D:/Rtemp/forClustering/coefficients_clustered_BATpos.xlsx"
rt_gap      <- 0.1        # unit: minutes
pad_width   <- 2
keep_rt_row <- TRUE 
id_header   <- "Identifier"

## packages
for (p in c("readxl", "writexl"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(readxl); library(writexl)

## read 
df <- readxl::read_excel(input_file, col_names = TRUE, .name_repair = "minimal")
ids        <- as.character(df[[1]]) 
feat_names <- colnames(df)[-1]

rt_pos <- which(ids == "RT")
if (length(rt_pos) != 1) stop("Expected exactly one row whose first column is 'RT'.")
rt <- suppressWarnings(as.numeric(unlist(df[rt_pos, -1], use.names = FALSE)))
if (any(is.na(rt))) stop("Some retention-time values are missing or non-numeric.")

prot_pos <- setdiff(which(!is.na(ids) & ids != "RT"), rt_pos)
uni <- ids[prot_pos]

M <- as.matrix(df[prot_pos, -1])  
if (!is.numeric(M)) 
  M <- matrix(suppressWarnings(as.numeric(M)), nrow = length(prot_pos),
              dimnames = dimnames(M))
M[is.na(M)] <- 0 

message(sprintf("Loaded %d proteins x %d features; RT range %.3f-%.3f min.",
                nrow(M), ncol(M), min(rt), max(rt)))

## cluster one protein
fmt <- paste0("%s_cluster%0", pad_width, "d")
cluster_row <- function(coef, uni_i) {
  out <- rep("0", length(coef))
  nz  <- which(coef != 0)  
  if (length(nz) == 0) return(out) 
  ord <- nz[order(rt[nz])]
  cid <- cumsum(c(TRUE, diff(rt[ord]) > rt_gap)) 
  out[ord] <- sprintf(fmt, uni_i, cid)
  out
}

## apply
res <- matrix("0", nrow(M), ncol(M), dimnames = list(NULL, feat_names))
for (i in seq_len(nrow(M))) res[i, ] <- cluster_row(M[i, ], uni[i])

## write
out_df <- data.frame(Identifier = uni, res, check.names = FALSE,
                     stringsAsFactors = FALSE)
names(out_df)[1] <- id_header
if (keep_rt_row) {
  rt_row <- as.data.frame(as.list(c("RT", as.character(rt))),
                          stringsAsFactors = FALSE)
  names(rt_row) <- names(out_df)
  out_df <- rbind(rt_row, out_df)
}
writexl::write_xlsx(out_df, output_file)
message("Wrote ", output_file)