## Ces2h high/low abundance group vs metabolic phenotypes
# Inputs: Ces2h_groups.csv (python outcome); (6) Physiological_data.csv (retrieved from Xiao et al. Cell 2022)
# Output : Ces2h_phenotype_association.csv

group_file <- "C:/ChouchaniLab/Pytemp/ces2hprotein/Ces2h_groups.csv"
pheno_file <- "C:/ChouchaniLab/Rtemp/ces2hphenotype/(6) Physiological_data.csv"
out_file   <- "C:/ChouchaniLab/Rtemp/ces2hphenotype/Ces2h_phenotype_association.csv"

grp   <- read.csv(group_file, check.names = FALSE)
pheno <- read.csv(pheno_file, check.names = FALSE, na.strings = c("NA", ""))

dat <- merge(pheno, grp[, c("mouse_id", "group")],
             by.x = "Sample_ID1", by.y = "mouse_id")
stopifnot(nrow(dat) == nrow(pheno))           # every mouse matched

dat$high <- as.integer(dat$group == "High")
dat$old  <- as.integer(dat$age == "old")

# excluding non-phenotype columns
meta_cols <- c("channel", "Sample_ID", "Sample_ID1", "Mouse_name", "Plex", "age1",
               "Cage", "Rack", "Group", "index", "age", "group", "high", "old")
phenos <- setdiff(names(pheno), meta_cols)

# categorize
category_of <- function(p) {
  if (grepl("^EE ",   p)) return("Energy expenditure")
  if (grepl("^vO2 ",  p)) return("VO2")
  if (grepl("^vCO2 ", p)) return("VCO2")
  if (grepl("^rq ",   p)) return("Respiratory quotient")
  if (p %in% c("body weight", "fat mass", "lean mass",
               "fat percent week 8", "fat percent increase")) return("Body composition")
  if (p == "fasting glucose") return("Glucose")
  if (p %in% c("food intake", "caloric absorption")) return("Intake/absorption")
  if (p == "movement") return("Activity")
  "Technical"
}
cat_order  <- c("Body composition", "Glucose", "Intake/absorption", "Activity",
                "Energy expenditure", "VO2", "VCO2", "Respiratory quotient", "Technical")
temp_rank  <- function(p) if (grepl("TN/", p)) 1 else if (grepl("RT/", p)) 2 else if (grepl("cold/", p)) 3 else 0
phase_rank <- function(p) if (grepl("/day", p)) 1 else if (grepl("/night", p)) 2 else 0

# fit one model per phenotype
res <- do.call(rbind, lapply(phenos, function(p) {
  d   <- dat[!is.na(dat[[p]]), ]
  d$z <- (d[[p]] - mean(d[[p]])) / sd(d[[p]])          # z-score: effect in SD units
  fit <- lm(z ~ high + old, data = d)
  ci  <- confint(fit)["high", ]
  data.frame(Phenotype = p,
             Category  = category_of(p),
             SMD       = unname(coef(fit)["high"]),
             CI_low    = unname(ci[1]),
             CI_high   = unname(ci[2]),
             P         = summary(fit)$coefficients["high", "Pr(>|t|)"],
             N         = nrow(d),
             check.names = FALSE)
}))

res$q <- p.adjust(res$P, method = "BH")

# output
ord <- order(match(res$Category, cat_order),
             sapply(res$Phenotype, temp_rank),
             sapply(res$Phenotype, phase_rank),
             res$Phenotype)
res <- res[ord, c("Phenotype", "Category", "SMD", "CI_low", "CI_high", "P", "q", "N")]
names(res) <- c("Phenotype", "Category", "Std. mean difference (High - Low)",
                "95% CI low", "95% CI high", "P", "q (FDR)", "N")

write.csv(res, out_file, row.names = FALSE)
print(res, row.names = FALSE, digits = 3)
cat("\nSaved:", out_file, "\n")
