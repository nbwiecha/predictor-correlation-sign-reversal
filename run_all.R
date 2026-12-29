# Reproduces Tables 1-2, Figures 1-5, and the NHANES correlations in
# "Impact of predictor correlation on point estimate stability and sign reversal".
# Run from this folder, e.g. Rscript run_all.R
#
#   00_nhanes_data.R          builds the NHANES 2001-2002 analysis data from public files
#   01_two_predictor_sims.R   Table 1, Table 2 percentages, Figure 1 results (a few minutes)
#   02_multi_predictor_sims.R linear regression with p > 2 predictors (about 4 minutes)
#   03_logistic_sims.R        logistic regression with p > 2 predictors (about 15 minutes)
#   04_nhanes_example.R       NHANES PCB / telomere length example
#   05_figures.R              Figures 1-5 (Figure 3 from odds ratios published by Lin et al.)
#
# The correlations reported for the prenatal lead example use restricted data and
# are not reproduced here.

code_dir <- getwd()
out_dir <- file.path(code_dir, "output")
dir.create(out_dir, showWarnings = FALSE)

# Folder holding the NHANES 2001-2002 .xpt files (see README.md)
nhanes_dir <- file.path(code_dir, "nhanes_2001")
nhanes_file <- file.path(out_dir, "nhanes_2001.Rdata")

for (f in c("00_nhanes_data.R", "01_two_predictor_sims.R", "02_multi_predictor_sims.R",
            "03_logistic_sims.R", "04_nhanes_example.R", "05_figures.R")) {
  cat("\n==========", f, "==========\n")
  source(file.path(code_dir, f), local = new.env())
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
