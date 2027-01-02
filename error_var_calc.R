library(lme4)
# 1. Read the CSV (swap to "main_randomisation.csv" when ready)
csv_path <- "pilot_randomisation.csv"
df <- read.csv(csv_path, stringsAsFactors = FALSE, strip.white = TRUE)

# 2. Harmonise column name if using an earlier CSV exported with "length"
if (!"width_mm" %in% names(df) && "length" %in% names(df)) {
  names(df)[names(df) == "length"] <- "width_mm"
}

# 3. Ensure correct types and drop rows where mass hasn't been recorded yet
df$block      <- factor(trimws(as.character(df$block)))
df$tape_type  <- factor(trimws(as.character(df$tape_type)))
width_clean   <- trimws(sub("mm$", "", as.character(df$width_mm), ignore.case = TRUE))
df$width_f    <- factor(width_clean, levels = c("8", "16", "24"), labels = c("8mm", "16mm", "24mm"))
df$total_mass_g <- suppressWarnings(as.numeric(df$total_mass_g))

df_clean <- df[!is.na(df$total_mass_g), ]
if (nrow(df_clean) == 0) {
  stop("No recorded values in 'total_mass_g' yet. Fill in the CSV before fitting.")
}

cat(sprintf("Loaded %d complete observations across %d block(s).\n\n",
            nrow(df_clean), nlevels(droplevels(df_clean$block))))

# 4. Fixed-effects blocks (ANOVA / OLS)
fit_lm <- lm(total_mass_g ~ tape_type * width_f + block, data = df_clean)
anova_tab <- anova(fit_lm)

sigma2_lm <- summary(fit_lm)$sigma^2
sigma_lm  <- summary(fit_lm)$sigma
ms_error  <- anova_tab["Residuals", "Mean Sq"]
df_error  <- df.residual(fit_lm)

cat("--- Fixed-Effects Blocks (lm) ---\n")
print(anova_tab)
cat(sprintf("\nResidual variance (sigma^2 / MS_Error): %.4f (SD = %.4f, df = %d)\n\n",
            ms_error, sigma_lm, df_error))

# 5. Random-effects blocks (variance components)
if (nlevels(droplevels(df_clean$block)) >= 2) {
  if (requireNamespace("lme4", quietly = TRUE)) {
    fit_re <- lme4::lmer(total_mass_g ~ tape_type * width_f + (1 | block), data = df_clean)
    vc_df  <- as.data.frame(lme4::VarCorr(fit_re))

    var_block <- vc_df[vc_df$grp == "block", "vcov"]
    var_resid <- vc_df[vc_df$grp == "Residual", "vcov"]
    icc_block <- var_block / (var_block + var_resid)

    cat("--- Random-Effects Blocks (lme4::lmer) ---\n")
    print(vc_df[, c("grp", "vcov", "sdcor")])
    cat(sprintf("\nBlock variance: %.4f | Residual variance: %.4f | Block ICC: %.3f\n",
                var_block, var_resid, icc_block))
    if (lme4::isSingular(fit_re)) {
      cat("Note: Singular fit detected (block variance is at or near 0).\n")
    }
  } else if (requireNamespace("nlme", quietly = TRUE)) {
    fit_re <- nlme::lme(total_mass_g ~ tape_type * width_f, random = ~ 1 | block, data = df_clean)
    vc_mat <- nlme::VarCorr(fit_re)

    var_block <- as.numeric(vc_mat["(Intercept)", "Variance"])
    var_resid <- as.numeric(vc_mat["Residual", "Variance"])
    icc_block <- var_block / (var_block + var_resid)

    cat("--- Random-Effects Blocks (nlme::lme; lme4 not installed) ---\n")
    print(vc_mat)
    cat(sprintf("\nBlock variance: %.4f | Residual variance: %.4f | Block ICC: %.3f\n",
                var_block, var_resid, icc_block))
    if (!is.na(var_block) && var_block < 1e-8) {
      cat("Note: Block variance is at or near 0.\n")
    }
  } else {
    cat("Skipping random-effects model: neither 'lme4' nor 'nlme' is installed.\n")
  }
} else {
  cat("Skipping random-effects model: need at least 2 blocks with recorded data.\n")
}
