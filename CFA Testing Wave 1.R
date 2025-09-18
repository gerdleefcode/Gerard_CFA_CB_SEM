# Load packages
library(dplyr)
library(psych)
library(lavaan)
library(semTools)

# Divert output to a file named "Gerard_CFA_Output_Ver_Gerard_250915.txt"
sink("Gerard_CFA_Output_Ver_Wave1_Gerard_250917.txt")

# Read data
data_used <- read.csv("CLPM Dataset for CFA.csv", header = TRUE)

# CFA model
model_full <- '
  R1TaskTechnologyFit =~ R1TaskTechnologyFit1 + R1TaskTechnologyFit2 + R1TaskTechnologyFit3 + R1TaskTechnologyFit4 + R1TaskTechnologyFit5 + R1TaskTechnologyFit6
  R1PsychologicalWellBeing =~ R1PsychologicalWellBeing1 + R1PsychologicalWellBeing2 + R1PsychologicalWellBeing3 + R1PsychologicalWellBeing4 + R1PsychologicalWellBeing5
  R1PhysicalWellBeing =~ R1PhysicalWellBeing1 + R1PhysicalWellBeing2 + R1PhysicalWellBeing3
'

# Output Statistics
fit_full <- sem(model = model_full, data = data_used, std.lv = TRUE, meanstructure = TRUE, estimator = "MLR")
summary(fit_full, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)

# -----------------------------
# Validity / Reliability Checks
# -----------------------------

# ---- Define item sets per construct (used for alpha & HTMT) ----
item_lists <- list(
  R1TaskTechnologyFit       = paste0("R1TaskTechnologyFit", 1:6),
  R1PsychologicalWellBeing  = paste0("R1PsychologicalWellBeing", 1:5),
  R1PhysicalWellBeing       = paste0("R1PhysicalWellBeing", 1:3)
)

# ---- 1) Internal consistency: Cronbach's alpha ----
alpha_df <- lapply(names(item_lists), function(cn) {
  items <- item_lists[[cn]]
  a <- psych::alpha(data_used[, items], warnings = FALSE, check.keys = TRUE, na.rm = TRUE)
  data.frame(construct = cn, alpha = unname(a$total$raw_alpha), std_alpha = unname(a$total$std.alpha))
}) |> bind_rows()
print(alpha_df)

# ---- 2) Convergent validity: CR and AVE from lavaan ----
cr_ave_from_lavaan <- function(fit) {
  SS <- standardizedSolution(fit)
  L <- SS[SS$op == "=~", c("lhs","rhs","est.std")]      # standardized loadings
  # residual variances for observed indicators:
  Theta <- SS[SS$op == "~~" & SS$lhs == SS$rhs & SS$lhs %in% L$rhs, c("lhs","est.std")]
  names(Theta) <- c("item","theta")
  
  res <- lapply(split(L, L$lhs), function(df) {
    lambdas <- df$est.std
    items   <- df$rhs
    thetas  <- Theta$theta[match(items, Theta$item)]
    # Composite Reliability (Raykov/Jöreskog-style)
    CR  <- (sum(lambdas))^2 / ((sum(lambdas))^2 + sum(thetas))
    # Average Variance Extracted
    AVE <- sum(lambdas^2) / (sum(lambdas^2) + sum(thetas))
    data.frame(construct = unique(df$lhs), CR = CR, AVE = AVE)
  })
  bind_rows(res)
}
cr_ave_df <- cr_ave_from_lavaan(fit_full)
print(cr_ave_df)

# ---- 3) Discriminant validity: Fornell–Larcker ----
lv_cor <- lavInspect(fit_full, "cor.lv")               # latent variable correlations
# Build Fornell–Larcker matrix: diag = sqrt(AVE), off-diagonal = correlations
FL <- lv_cor
diag(FL) <- sqrt(cr_ave_df$AVE[match(rownames(FL), cr_ave_df$construct)])
cat("\nFornell–Larcker matrix (diag = sqrt(AVE)):\n")
print(round(FL, 3))
# Rule of thumb: sqrt(AVE) on the diagonal should exceed the correlations in the same row/column.

# ---- 4) Discriminant validity: HTMT (item-correlation based) ----
compute_htmt <- function(data, item_list) {
  constructs <- names(item_list)
  all_items <- unique(unlist(item_list))
  C <- cor(data[, all_items], use = "pairwise.complete.obs")
  HTMT <- matrix(NA_real_, length(constructs), length(constructs),
                 dimnames = list(constructs, constructs))
  for (i in seq_along(constructs)) {
    for (j in seq_along(constructs)) {
      if (i >= j) next
      Ai <- item_list[[i]]
      Bj <- item_list[[j]]
      # Heterotrait correlations (A with B)
      het <- abs(C[Ai, Bj, drop = FALSE])
      het_mean <- mean(het, na.rm = TRUE)
      # Monotrait correlations within A and within B (lower triangles)
      A_within <- abs(C[Ai, Ai, drop = FALSE]); A_within_mean <- mean(A_within[lower.tri(A_within)], na.rm = TRUE)
      B_within <- abs(C[Bj, Bj, drop = FALSE]); B_within_mean <- mean(B_within[lower.tri(B_within)], na.rm = TRUE)
      HTMT[i, j] <- het_mean / sqrt(A_within_mean * B_within_mean)
      HTMT[j, i] <- HTMT[i, j]
    }
  }
  HTMT
}
htmt_mat <- compute_htmt(data_used, item_lists)
cat("\nHTMT matrix:\n")
print(round(htmt_mat, 3))
# Rule of thumb: HTMT < 0.85 (strict) or < 0.90 (lenient).

# Stop diverting output and return to the console
sink()