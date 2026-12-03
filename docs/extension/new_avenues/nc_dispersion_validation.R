# Cross-check Theta_O (pooled M0, hull, n-weighted) for nc_dispersion_validation.py.
# Usage: Rscript nc_dispersion_validation.R OUT_DIR   (reads OUT_DIR/units2024.csv written by the .py)
suppressMessages(devtools::load_all("package/eiPartialID", quiet = TRUE))
u <- read.csv(file.path(commandArgs(TRUE)[1], "units2024.csv"))
fit <- eiBounds(x = u$x, t = u$t, n = u$n, model = "M0", weights = "n", ci = "none", tests = FALSE, target = "model")
print(fit)
