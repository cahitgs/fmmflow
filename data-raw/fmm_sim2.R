# Generates the packaged fmm_sim2 dataset: the second tutorial example, a
# population of the same kind as fmm_sim under harder conditions, with a
# covariate and a distal outcome.
#
#   N = 800. Three classes. Class membership depends on a standard normal
#   covariate x through a multinomial logit with class 1 as reference:
#   logit(class 2) = -0.65 + 0.6 x, logit(class 3) = -1.50 - 0.9 x, which
#   gives marginal proportions of about .52/.31/.16.
#   Indicators: the fmm_sim population with the class differences in the
#   intercepts shrunk to 35% of their size (entropy about .68 at the
#   generating values); 10% of the indicator values deleted completely at
#   random.
#   Distal outcome z: normal with unit variance and class means 0, 0.6, 1.4.
devtools::load_all(".")

tutorial_nu <- attr(fmm_sim, "population")$intercepts
centre <- colMeans(tutorial_nu)
nu <- sweep(sweep(tutorial_nu, 2, centre) * 0.35, 2, centre, "+")
logit_coef <- rbind(class2 = c(intercept = -0.65, x = 0.6),
                    class3 = c(intercept = -1.50, x = -0.9))
distal_means <- c(0, 0.6, 1.4)

set.seed(20261120)
n <- 800
x <- stats::rnorm(n)
eta <- cbind(0, logit_coef[1, 1] + logit_coef[1, 2] * x,
             logit_coef[2, 1] + logit_coef[2, 2] * x)
prob <- exp(eta) / rowSums(exp(eta))
cls <- apply(prob, 1, function(p) sample.int(3L, 1L, prob = p))
fmm_sim2 <- simulate_fmm(n = n, props = colMeans(prob), intercepts = nu,
                         missing = 0.10, class = cls)
fmm_sim2$x <- x
fmm_sim2$z <- distal_means[cls] + stats::rnorm(n)
fmm_sim2 <- fmm_sim2[c("id", paste0("y", 1:6), "x", "z", "class")]
pop <- attr(simulate_fmm(n = n, props = colMeans(prob), intercepts = nu, seed = 1),
            "population")
pop$missing <- rep(0.10, 6)
pop$covariate <- logit_coef
pop$distal_means <- distal_means
pop$distal_sd <- 1
attr(fmm_sim2, "population") <- pop

save(fmm_sim2, file = file.path("data", "fmm_sim2.rda"), compress = "bzip2", version = 3)
cat("fmm_sim2.rda written:", nrow(fmm_sim2), "rows; class counts",
    paste(table(fmm_sim2$class), collapse = "/"), "; missing share",
    round(mean(is.na(fmm_sim2[paste0("y", 1:6)])), 3), "\n")
