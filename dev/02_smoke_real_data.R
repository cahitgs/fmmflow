# End-to-end smoke run on real SPSS data (NOT part of the package or its
# tests; results land in dev/out/). Set FMMFLOW_SAV_PATH and adjust the
# indicator selection for your analysis.

devtools::load_all(".")
if (!requireNamespace("haven", quietly = TRUE)) {
  install.packages("haven", type = "binary")
}

# The data file is not part of the repository: give its path in the
# environment variable FMMFLOW_SAV_PATH.
sav_path <- Sys.getenv("FMMFLOW_SAV_PATH")
if (!nzchar(sav_path)) stop("Set FMMFLOW_SAV_PATH to the path of the SPSS file.")
d_raw <- haven::read_sav(sav_path)
d <- as.data.frame(haven::zap_labels(d_raw))
cat("Rows:", nrow(d), "| Columns:", ncol(d), "\n")
print(names(d))

# Indicator set: the academic-pressure subscale scores plus test anxiety
# (totals like eğitim_stresi_toplam and the Z-duplicates are excluded).
ind <- c("psikolojik_baskı", "kısıtlama", "asırı_yüksek_beklenti",
         "aile_öğretmen_beklentileri", "kendine_ilişkin_beklenti",
         "sınav_kaygısı")
stopifnot(all(ind %in% names(d)))

chk <- check_fmm_data(d, ind)
print(chk)

dir.create("dev/out", showWarnings = FALSE, recursive = TRUE)
st <- fmm_starts(16, 4, seed = 1)

lpa_run <- fit_fmm(d, ind, classes = 1:4, model = "lpa", starts = st)
fma_run <- fit_fmm(d, ind, classes = 1:4, model = "fma", starts = st)

tab <- fit_table(list(lpa_run, fma_run), digits = 2,
                 file = "dev/out/real_data_fit_table.csv")
print(tab)

best_k <- summary(fma_run)$best[["BIC"]]
p1 <- plot_ic(fma_run)
p2 <- plot_profiles(fma_run$fits[[paste0("k", best_k)]], standardized = TRUE)
ggplot2::ggsave("dev/out/real_data_ic.png", p1, width = 7, height = 4.5, dpi = 150)
ggplot2::ggsave("dev/out/real_data_profiles.png", p2, width = 7, height = 4.5, dpi = 150)
cat("Wrote dev/out/real_data_fit_table.csv and PNG plots.\n")
