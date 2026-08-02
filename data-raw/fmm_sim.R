# Generates the packaged fmm_sim dataset. Population parameters mirror the
# original JS generator (generate_fmm_data.mjs) used for the Mplus demo data;
# values differ because the RNG differs, which is intentional -- gold-standard
# tests run on the shipped Mplus dataset (inst/extdata/fmm_demo.dat), not on
# fmm_sim.
devtools::load_all(".")
set.seed(20260619)
fmm_sim <- simulate_fmm()
dir.create("data", showWarnings = FALSE)
save(fmm_sim, file = file.path("data", "fmm_sim.rda"), compress = "bzip2",
     version = 3)
cat("fmm_sim.rda written:", nrow(fmm_sim), "rows\n")
