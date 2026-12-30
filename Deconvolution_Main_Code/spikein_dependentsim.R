library(edgeR)
library(dependentsimr)
library(dtangle)


set.seed(42)
N          <- 40  # Augmented cohort size (20 CTL, 20 AD)
n_reps     <- 20
cell_types <- c("Neuron", "Astrocyte", "Oligodendrocyte", "Microglia")

genes  <- Reduce(intersect, lapply(pb_list[cell_types], rownames))
donors <- Reduce(intersect, lapply(pb_list[cell_types], colnames))

mat_list <- lapply(cell_types, function(ct) as.matrix(pb_list[[ct]][genes, donors]))
names(mat_list) <- cell_types

# Retain genes expressed (mean count >= 1) in AT LEAST ONE lineage and with variance > 0
expressed_any <- Reduce(`|`, lapply(mat_list, function(m) rowMeans(m) >= 1))
has_var       <- Reduce(`&`, lapply(mat_list, function(m) apply(m, 1, var) > 0))
valid_genes   <- genes[expressed_any & has_var]
mat_list      <- lapply(mat_list, function(m) m[valid_genes, ])

# ------------------------------------------------------------------------------
# 2. FIT dependentsimR STRUCTURES 
# ------------------------------------------------------------------------------
rs_list  <- lapply(mat_list, function(m) get_random_structure(list(data = m), method = "pca", rank = 3, types = "DESeq2"))
names(rs_list) <- cell_types

# Reference expression matrix (genes x cell types) for dtangle
cpm_ref <- sapply(cell_types, function(ct) rowMeans(edgeR::cpm(mat_list[[ct]])))

# Select 400 neuronal and 100 microglia marker spikes (|log2FC| in [1.5, 3.0])
neu_markers   <- names(which(cpm_ref[, "Neuron"] > 5 & log2((cpm_ref[, "Neuron"] + 0.5) / (rowMeans(cpm_ref[, -1]) + 0.5)) >= 1.5))
mg_markers    <- names(which(cpm_ref[, "Microglia"] > 5 & log2((cpm_ref[, "Microglia"] + 0.5) / (rowMeans(cpm_ref[, -4]) + 0.5)) >= 1.5))

spiked_neu    <- sample(neu_markers, 400, replace = FALSE)
spiked_mg     <- sample(setdiff(mg_markers, spiked_neu), 100, replace = FALSE)
spiked_genes  <- c(spiked_neu, spiked_mg)

true_log2fc   <- c(
  sample(c(-1, 1), 400, replace = TRUE) * runif(400, 1.5, 3.0),
  sample(c(-1, 1), 100, replace = TRUE) * runif(100, 1.5, 3.0)
)
names(true_log2fc) <- spiked_genes

# ------------------------------------------------------------------------------
# 3. BENCHMARK SIMULATION FUNCTION (WITH DTANGLE DECONVOLUTION)
# ------------------------------------------------------------------------------
run_replicate <- function(target_neu_ctl, target_neu_ad, is_null = FALSE, bulk_disp = 0.05) {
  # 1. Draw augmented synthetic counts for all 4 lineages
  synth_cpm <- lapply(cell_types, function(ct) {
    cnt <- draw_from_multivariate_corr(rs_list[[ct]], n_samples = N)[[1]]
    cnt[!is.finite(cnt) | cnt < 0] <- 0
    edgeR::cpm(cnt)
  })
  names(synth_cpm) <- cell_types
  
  # 2. Simulate 4-cell Dirichlet-like proportions with realistic scatter
  p_neu <- pmax(pmin(c(rnorm(N / 2, target_neu_ctl, 0.05), rnorm(N / 2, target_neu_ad, 0.05)), 0.85), 0.10)
  rem   <- 1 - p_neu
  # Distribute remainder across glia (Astrocyte: 40%, Oligo: 40%, Microglia: 20%)
  props <- data.frame(
    Neuron          = p_neu,
    Astrocyte       = rem * 0.40,
    Oligodendrocyte = rem * 0.40,
    Microglia       = rem * 0.20
  )
  
  meta <- data.frame(
    id        = paste0("SimDonor_", 1:N),
    pathology = factor(rep(c("CTL", "AD"), each = N / 2), levels = c("CTL", "AD")),
    props
  )
  
  # 3. Apply spikes to AD donors if not pure null
  ad_idx <- (N / 2 + 1):N
  if (!is_null) {
    for (g in spiked_neu) synth_cpm[["Neuron"]][g, ad_idx]    <- synth_cpm[["Neuron"]][g, ad_idx] * (2 ^ true_log2fc[g])
    for (g in spiked_mg)  synth_cpm[["Microglia"]][g, ad_idx] <- synth_cpm[["Microglia"]][g, ad_idx] * (2 ^ true_log2fc[g])
  }
  
  # 4. In silico bulk mixing
  counts <- matrix(0, length(valid_genes), N, dimnames = list(valid_genes, meta$id))
  for (i in 1:N) {
    mu_cpm <- Reduce(`+`, lapply(cell_types, function(ct) meta[i, ct] * synth_cpm[[ct]][, i]))
    counts[, i] <- rnbinom(length(valid_genes), mu = mu_cpm * 30, size = 1 / bulk_disp)
  }
  
  # 5. Deconvolution via dtangle (find_markers + deconvolve)
  X_log <- log2(t(cpm_ref) + 0.5)
  Y_log <- log2(t(counts) + 0.5)
  mkr   <- dtangle::find_markers(Y = Y_log, references = X_log, data_type = "rna-seq", marker_method = "diff")$L
  est   <- dtangle::dtangle(Y = Y_log, references = X_log, markers = mkr, n_markers = 0.01, data_type = "rna-seq")$estimates
  meta$est_prop_neu <- est[, "Neuron"]
  
  # 6. Fit Models: Unadjusted vs Estimated (dtangle) vs Oracle (True)
  fit_degs <- function(design_formula) {
    design <- model.matrix(design_formula, data = meta)
    dge    <- calcNormFactors(DGEList(counts = counts, group = meta$pathology))
    fit    <- glmQLFit(estimateDisp(dge, design, robust = TRUE), design)
    res    <- topTags(glmQLFTest(fit, coef = "pathologyAD"), n = Inf)$table
    rownames(res[res$FDR < 0.05, ])
  }
  
  degs_un    <- fit_degs(~ pathology)
  degs_est   <- fit_degs(~ pathology + est_prop_neu)
  degs_ora   <- fit_degs(~ pathology + Neuron)
  
  # Summarize performance
  calc_row <- function(degs, model_name) {
    spk_rec <- if (is_null) 0 else sum(spiked_genes %in% degs)
    fp      <- if (is_null) length(degs) else sum(!degs %in% spiked_genes)
    data.frame(Model = model_name, Total_DEGs = length(degs), Spikes_Recovered = spk_rec, False_Positives = fp)
  }
  
  rbind(
    calc_row(degs_un,  "Unadjusted"),
    calc_row(degs_est, "Adjusted_Estimated (dtangle)"),
    calc_row(degs_ora, "Adjusted_Oracle (True)")
  )
}

# ------------------------------------------------------------------------------
# 4. REPLICATES ACROSS SCENARIOS 
# ------------------------------------------------------------------------------
run_scenario <- function(ctl_p, ad_p, label, is_null = FALSE, reps = 20) {
  do.call(rbind, lapply(1:reps, function(r) {
    df <- run_replicate(ctl_p, ad_p, is_null = is_null)
    df$Scenario  <- label
    df$Replicate <- r
    df
  }))
}

cat("Running Moderate Shift...\n")
res_mod <- run_scenario(0.50, 0.44, "Moderate_Shift", is_null = FALSE, reps = n_reps)

cat("Running Severe Shift...\n")
res_sev <- run_scenario(0.50, 0.25, "Severe_Shift", is_null = FALSE, reps = n_reps)

cat("Running Pure Null Severe Shift...\n")
res_nul <- run_scenario(0.50, 0.25, "Null_Severe_Shift", is_null = TRUE, reps = n_reps)

# ------------------------------------------------------------------------------
# 5. AGGREGATE CONFUSION MATRIX & METRICS (MEAN & SD)
# ------------------------------------------------------------------------------
all_runs <- rbind(res_mod, res_sev, res_nul)
total_genes <- length(valid_genes) # ~12874

# Confusion matrix components
all_runs$TP <- all_runs$Spikes_Recovered
all_runs$FP <- all_runs$False_Positives
all_runs$FN <- ifelse(all_runs$Scenario == "Null_Severe_Shift", 0, 500 - all_runs$TP)
all_runs$TN <- ifelse(all_runs$Scenario == "Null_Severe_Shift",
                      total_genes - all_runs$FP,
                      (total_genes - 500) - all_runs$FP)

# Performance metrics (Recall, Empirical FDR, Precision)
all_runs$Recall        <- ifelse(all_runs$Scenario == "Null_Severe_Shift", NA, all_runs$TP / 500)
all_runs$Empirical_FDR <- ifelse(all_runs$Total_DEGs == 0, 0, all_runs$FP / all_runs$Total_DEGs)
all_runs$Precision     <- 1 - all_runs$Empirical_FDR

# 1. Aggregate confusion matrix counts
confusion_table <- aggregate(
  cbind(TP, TN, FP, FN) ~ Scenario + Model,
  data = all_runs,
  FUN = function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
)

# 2. Aggregate percentage metrics
summary_metrics <- aggregate(
  cbind(Recall, Empirical_FDR, Precision) ~ Scenario + Model,
  data = all_runs,
  na.action = na.pass,
  FUN = function(x) {
    if (all(is.na(x))) {
      return("—")
    } else {
      sprintf("%.1f%% (%.1f%%)", mean(x, na.rm = TRUE) * 100, sd(x, na.rm = TRUE) * 100)
    }
  }
)

# 3. Merge into a single final table
final_summary <- merge(confusion_table, summary_metrics, by = c("Scenario", "Model"), sort = FALSE)

print(final_summary)
write.csv(final_summary, "benchmark_dependentsimr_4ct_summary.csv", quote = FALSE, row.names = FALSE)