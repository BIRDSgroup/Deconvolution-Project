runDEGs_permutationTest = function(bulkcounts_file, metadata_file, covariate_names,
                                   sampleID, cellproportions_file, B = 100, seed = 1,
                                   workers = 4) {
  library(edgeR)
  library(dplyr)
  library(future.apply)
  
  set.seed(seed)
  
  bulkcounts = read.csv(bulkcounts_file, header = TRUE, row.names = 1, check.names = FALSE)
  metadata_df = read.csv(metadata_file, header = TRUE)
  protein_coding = read.csv("protein_coding_ensemble_hgnclist.csv")
  
  bulkcounts.num = as.matrix(bulkcounts)
  bulkcounts.num = bulkcounts.num[rownames(bulkcounts.num) %in% protein_coding$target_id, ]
  row_sums = rowSums(bulkcounts.num)
  bulkcounts.num = bulkcounts.num[which(row_sums != 0), ]
  
  samples = colnames(bulkcounts.num)
  metadata_df = metadata_df[match(samples, metadata_df[[sampleID]]), ]
  stopifnot(all(samples == metadata_df[[sampleID]]))
  
  group = factor(metadata_df[["pathology"]])
  group = relevel(group, ref = "CTL")
  
  factor_vars = c("msex", "sex", "sequencingBatch", "race")
  numeric_vars = c("RIN", "pmi", "ageDeath", "age_death", "rRNA.rate")
  for (cov in covariate_names) {
    if (cov %in% factor_vars) {
      metadata_df[[cov]] = as.factor(metadata_df[[cov]])
    } else if (cov %in% numeric_vars) {
      metadata_df[[cov]] = as.numeric(metadata_df[[cov]])
    }
  }
  
  cellproportions = read.csv(cellproportions_file, header = TRUE, row.names = 1, check.names = FALSE)
  cellproportions = cellproportions[match(samples, rownames(cellproportions)), ]
  stopifnot(all(samples == rownames(cellproportions)))
  cellproportions[] = lapply(cellproportions, as.numeric)
  
  celltype_cols = colnames(cellproportions)
  covariate_formula = paste(c(covariate_names, celltype_cols), collapse = "+")
  design_formula = as.formula(paste("~ group +", covariate_formula))
  
  fit_and_count = function(props_df) {
    md = cbind(metadata_df, props_df)
    design = model.matrix(design_formula, data = md)
    
    dge = DGEList(counts = bulkcounts.num, group = group)
    y = calcNormFactors(dge, method = "TMM")
    y = estimateDisp(y, design, robust = TRUE)
    fit = glmQLFit(y, design = design)
    qlf = glmQLFTest(fit, coef = 2)
    pvals = qlf$table
    pvals$adj_pval = stats::p.adjust(pvals$PValue, method = "BH")
    pvals$target_id = rownames(pvals)
    DEGs = left_join(pvals, protein_coding, by = "target_id")
    DEGs
  }
  
  base_name = tools::file_path_sans_ext(basename(bulkcounts_file))
  date_suffix = format(Sys.Date(), "%Y%m%d")
  
  perm_dir = file.path(dirname(bulkcounts_file), paste0("PermResults_", base_name))
  if (!dir.exists(perm_dir)) dir.create(perm_dir, recursive = TRUE)
  
  # ---- parallel permutation runs ----
  n = nrow(cellproportions)
  
  plan(multisession, workers = workers)
  
  message("Starting ", B, " permutations on ", workers, " workers for ", base_name)
  flush.console()
  
  n_sig_perm = future_sapply(seq_len(B), function(b) {
    perm_idx = sample(n)
    props_perm = cellproportions[perm_idx, , drop = FALSE]
    rownames(props_perm) = rownames(cellproportions)
    
    DEGs_perm = fit_and_count(props_perm)
    
    perm_output_file = file.path(perm_dir,
                                 paste0("DEGs_", base_name, "_CTC_perm", b, "_", date_suffix, ".csv"))
    write.csv(DEGs_perm, perm_output_file, row.names = FALSE, quote = FALSE)
    
    sum(DEGs_perm$adj_pval < 0.05, na.rm = TRUE)
  }, future.seed = TRUE)
  
  plan(sequential)  # release workers after this region finishes
  
  # ---- save summary of significant gene counts per permutation ----
  summary_df = data.frame(
    permutation = seq_len(B),
    n_sig_genes = n_sig_perm
  )
  summary_output_file = file.path(perm_dir,
                                  paste0("PermSummary_", base_name, "_CTC_", date_suffix, ".csv"))
  write.csv(summary_df, summary_output_file, row.names = FALSE, quote = FALSE)
  
  message("Done. ", B, " permutation results saved to ", perm_dir)
  flush.console()
  
  n_sig_perm
}
