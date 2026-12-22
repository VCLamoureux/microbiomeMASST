# UCSD_analysis_revised_2_fixed.R -- standalone microbial drug screen
#
# Run beside the input/ folder, or use:
# Rscript UCSD_analysis_revised_2_fixed.R --data-dir /path/to/03_drug_screen
# Optional: --output-dir /path/to/new/results
# In RStudio, source this file; the same folder lookup is used.
#
# Requires tidyverse, matrixStats and limma.
# Results are written to output_joint_holm/ by default.
#
# Primary analysis: fit ALL features before any specificity/spectral selection;
# directional positive-change component tests -> same-community max-p joint test
# -> ONE global Holm correction -> observed FC, specificity and spectral gates.
# This is family-wise error control for the modeled statistical hypotheses, not
# FDR or a guarantee of correct structural assignment/microbial causality.
# The observed twofold cutoff is separate from the default zero-effect test.

required_packages <- c("tidyverse", "matrixStats", "limma")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required R packages before running: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages({library(tidyverse); library(matrixStats); library(limma)})

UCSD_SCRIPT_FILE <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f) == 1L && file.exists(f)) normalizePath(f) else {
    of <- vapply(sys.frames(), function(x) if (is.character(x$ofile)) x$ofile[1] else "", character(1))
    of <- of[nzchar(of) & file.exists(of)]
    if (length(of)) normalizePath(tail(of, 1L)) else NA_character_
  }
})

empty_replicates <- function() data.frame(feature = character(), drug_group = character(),
  microbial_group = character(), sample_type = character(), time_h = numeric(), replicate = integer(),
  well = character(), filename = character(), peak_area = numeric(),
  log2_area_plus_offset = numeric(), detected = logical(), stringsAsFactors = FALSE)


# Vectorized control-comparison block (fold change only; no test).
# fc = (mean_sample + 1) / (mean_control + 1); pass = !is.na(fc) & fc > fc_cutoff.
compute_control_block <- function(mat, sample_cols, control_cols,
                                  prefix, fc_cutoff = 2) {
  sample_cols  <- intersect(sample_cols,  colnames(mat))
  control_cols <- intersect(control_cols, colnames(mat))
  mean_sample <- if (length(sample_cols) == 0) rep(NA_real_, nrow(mat)) else
    rowMeans2(mat[, sample_cols, drop = FALSE], na.rm = TRUE)
  mean_control <- if (length(control_cols) == 0) rep(NA_real_, nrow(mat)) else
    rowMeans2(mat[, control_cols, drop = FALSE], na.rm = TRUE)
  fc   <- (mean_sample + 1) / (mean_control + 1)
  pass <- !is.na(fc) & fc > fc_cutoff
  out <- data.frame(mean_sample, mean_control, fc, pass)
  colnames(out) <- c(paste0(prefix, "_mean_sample"), paste0(prefix, "_mean_control"),
                     paste0(prefix, "_fc"), paste0("pass_", prefix))
  out
}

# Vectorized drug-mixture specificity filter: mean in mixture g vs mean in all
# other mixtures; fc = (mean_drug + 1) / (mean_other + 1); pass = fc > fc_cutoff.
compute_specificity <- function(mat, sample_drug_map, fc_cutoff = 2,
                                drug_col = "drug", filename_col = "filename") {
  stopifnot(all(sample_drug_map[[filename_col]] %in% colnames(mat)))
  drug_to_cols <- split(match(sample_drug_map[[filename_col]], colnames(mat)),
                        sample_drug_map[[drug_col]])
  dplyr::bind_rows(lapply(names(drug_to_cols), function(d) {
    parent_cols <- drug_to_cols[[d]]
    other_cols  <- setdiff(unlist(drug_to_cols), parent_cols)
    mean_other <- if (length(other_cols) > 0)
      rowMeans2(mat[, other_cols, drop = FALSE], na.rm = TRUE) else rep(0, nrow(mat))
    mean_drug <- rowMeans2(mat[, parent_cols, drop = FALSE], na.rm = TRUE)
    fc <- (mean_drug + 1) / (mean_other + 1)
    data.frame(feature = rownames(mat), drug_group = d,
               spec_mean_drug = mean_drug, spec_mean_other = mean_other,
               spec_fc = fc, pass_specificity = !is.na(fc) & fc > fc_cutoff,
               stringsAsFactors = FALSE)
  }))
}

# Carbon-isotope annotation (marks ion_form = "carbon isotopes").
CARBON_ISO_MASS <- 1.0033
DEFAULT_RT_TOL  <- 0.1
DEFAULT_MZ_TOL  <- 0.0010

annotate_carbon_isotopes <- function(df, group_col = "ref_name",
                                     mz_col = "qry_mz", rt_col = "qry_RT",
                                     ion_col = "ion_form",
                                     rt_tol = DEFAULT_RT_TOL, mz_tol = DEFAULT_MZ_TOL) {
  groups <- split(seq_len(nrow(df)), df[[group_col]])
  ion <- df[[ion_col]]; mz <- df[[mz_col]]; rt <- df[[rt_col]]
  for (g in names(groups)) {
    idx <- groups[[g]]
    if (length(idx) < 2) next
    na_local <- which(is.na(ion[idx]) | ion[idx] == "")
    if (length(na_local) == 0) next
    for (li in na_local) {
      i <- idx[li]
      if (is.na(rt[i])) next
      for (j in idx) {
        if (i == j) next
        if (is.na(rt[j])) next
        if (mz[i] <= mz[j]) next
        if (abs(rt[i] - rt[j]) > rt_tol) next
        mz_diff <- mz[i] - mz[j]
        n_iso <- round(mz_diff / CARBON_ISO_MASS)
        if (n_iso >= 1 && abs(mz_diff - n_iso * CARBON_ISO_MASS) <= mz_tol) {
          ion[i] <- "carbon isotopes"
          break
        }
      }
    }
  }
  df[[ion_col]] <- ion
  df
}

# Monoisotopic delta-mass calculator (NA / unrecognized ion_form -> [M+H]+).
H_MASS   <- 1.00784
NA_MASS  <- 22.98977
K_MASS   <- 38.96371
NH4_MASS <- 18.03437
H2O_MASS <- 18.01056

calc_delta_mass <- function(ion_form, qry_mz, M) {
  if (is.na(M) || is.na(qry_mz)) return(NA_real_)
  ifn <- if (is.na(ion_form) || ion_form == "") "[M+H]+" else ion_form
  switch(ifn,
    "[M+H]+"        = qry_mz - H_MASS - M,
    "[M+Na]+"       = qry_mz - NA_MASS - M,
    "[M+K]+"        = qry_mz - K_MASS - M,
    "[M+NH4]+"      = qry_mz - NH4_MASS - M,
    "[M+H-H2O]+"    = qry_mz + H2O_MASS - H_MASS - M,
    "[M-H2O+H]+"    = qry_mz + H2O_MASS - H_MASS - M,
    "[M-H2O+K]+"    = qry_mz + H2O_MASS - K_MASS - M,
    "[M-H2O+NH4]+"  = qry_mz + H2O_MASS - NH4_MASS - M,
    "[M+H-2H2O]+"   = qry_mz + 2 * H2O_MASS - H_MASS - M,
    "[M+2H]+2"      = 2 * qry_mz - 2 * H_MASS - M,
    "[2M+H]+"       = (qry_mz - H_MASS) / 2 - M,
    "[2M+Na]+"      = (qry_mz - NA_MASS) / 2 - M,
    "[2M+NH4]+"     = (qry_mz - NH4_MASS) / 2 - M,
    "[2M+K]+"       = (qry_mz - K_MASS) / 2 - M,
    "[2M+H-H2O]+"   = (qry_mz + H2O_MASS - H_MASS) / 2 - M,
    "[2M+H-2H2O]+"  = (qry_mz + 2 * H2O_MASS - H_MASS) / 2 - M,
    NA_real_
  )
}

attach_delta_mass <- function(df, mono_mass_lookup,
                              inchikey_col = "split_inchikey",
                              mono_col = "drug_mono_mass") {
  lookup <- mono_mass_lookup %>% dplyr::distinct(.data[[inchikey_col]], .keep_all = TRUE)
  df %>%
    dplyr::left_join(lookup, by = inchikey_col) %>%
    dplyr::mutate(delta_mass = if (dplyr::n() == 0L) numeric(0) else mapply(calc_delta_mass, ion_form, qry_mz, .data[[mono_col]]))
}


# Number of replicates above the detection floor, per feature, for a column set.
n_detected <- function(mat, cols, floor) {
  cols <- intersect(cols, colnames(mat))
  if (length(cols) == 0) return(rep(NA_integer_, nrow(mat)))
  as.integer(rowSums2(mat[, cols, drop = FALSE] > floor, na.rm = TRUE))
}

# Well ID (e.g. "B7") from a UCSD filename such as group3_B7T72_2024....mzML.
well_from_filename <- function(x) sub("^.*_([A-H][0-9]+)T(0|72).*$", "\\1", x)

# Full-feature statistical core. No specificity or spectral selection occurs here.
# Primary component tests are directional: H0 effect <= test_log2_threshold.
# The default threshold is zero (positive change); an observed FC cutoff is a
# separate prioritization rule. A threshold of 1 instead tests a true effect
# greater than twofold on the log2(area + offset) scale.
#
# All ordinary two-sided p values below test a zero effect and are retained for
# transparent reporting. They are NOT the primary component p values combined
# into p_joint. Difference-in-differences and medium-time tests are descriptive.
# Global multiplicity correction must be applied only AFTER combining the raw
# p_joint values from EVERY feature, mixture and community.
run_full_mix_statistics <- function(y, grp, communities, ref = "Control",
                                    ci_level = 0.95,
                                    test_log2_threshold = 0) {
  if (!requireNamespace("limma", quietly = TRUE)) stop("Package 'limma' is required.")
  if (!requireNamespace("matrixStats", quietly = TRUE)) stop("Package 'matrixStats' is required.")
  y <- as.matrix(y)
  storage.mode(y) <- "double"
  if (!nrow(y) || !ncol(y) || ncol(y) != length(grp))
    stop("y must be a nonempty feature-by-sample matrix aligned to grp.")
  if (is.null(rownames(y)) || anyNA(rownames(y)) ||
      any(!nzchar(rownames(y))) || anyDuplicated(rownames(y)))
    stop("y must have nonmissing, unique feature identifiers as row names.")
  if (anyNA(grp)) stop("Missing group labels in grp.")
  if (!length(communities) || anyNA(communities) || anyDuplicated(communities) || ref %in% communities)
    stop("communities must be nonempty and unique, and must exclude the medium reference.")
  if (length(ci_level) != 1L || !is.finite(ci_level) || ci_level <= 0 || ci_level >= 1)
    stop("ci_level must be between zero and one.")
  if (length(test_log2_threshold) != 1L || !is.finite(test_log2_threshold) || test_log2_threshold < 0)
    stop("test_log2_threshold must be a finite, nonnegative scalar.")

  grp <- droplevels(factor(grp))
  required <- paste0(rep(c(communities, ref), each = 2L), "_T", c(0, 72))
  if (!all(required %in% levels(grp)))
    stop("Missing required group/time cells: ", paste(setdiff(required, levels(grp)), collapse = ", "))
  if (any(!levels(grp) %in% required))
    stop("Unexpected group/time cells: ", paste(setdiff(levels(grp), required), collapse = ", "))
  design <- stats::model.matrix(~ 0 + grp)
  colnames(design) <- levels(grp)
  if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design))
    stop("The group design must be full rank with residual degrees of freedom.")

  # Numeric contrasts avoid parsing community labels as R expressions.
  cv <- function(positive, negative) {
    v <- stats::setNames(numeric(ncol(design)), colnames(design))
    for (name in positive) v[name] <- v[name] + 1
    for (name in negative) v[name] <- v[name] - 1
    v
  }
  contrast_list <- list()
  for (g in communities) {
    contrast_list[[paste0(g, "|t72_vs_t0")]] <- cv(paste0(g, "_T72"), paste0(g, "_T0"))
    contrast_list[[paste0(g, "|group_vs_ctrl")]] <- cv(paste0(g, "_T72"), paste0(ref, "_T72"))
    contrast_list[[paste0(g, "|did")]] <- cv(c(paste0(g, "_T72"), paste0(ref, "_T0")),
                                                          c(paste0(g, "_T0"), paste0(ref, "_T72")))
  }
  medium_name <- paste0(ref, "|medium_t72_vs_t0")
  contrast_list[[medium_name]] <- cv(paste0(ref, "_T72"), paste0(ref, "_T0"))
  contrast_matrix <- do.call(cbind, contrast_list)
  colnames(contrast_matrix) <- names(contrast_list)

  n_feature <- nrow(y)
  feature_ids <- rownames(y)
  finite_input <- rowSums(!is.finite(y)) == 0L
  constant_feature <- rep(FALSE, n_feature)
  if (any(finite_input)) {
    yy <- y[finite_input, , drop = FALSE]
    constant_feature[finite_input] <- matrixStats::rowMaxs(yy) == matrixStats::rowMins(yy)
  }
  fit_indices <- which(finite_input)
  fit2 <- NULL
  model_warnings <- character()
  if (length(fit_indices) && any(!constant_feature[fit_indices])) {
    # Every finite feature is fitted, including constant/all-zero-input rows.
    # Nonfinite-input rows cannot be fitted, but remain in the returned family
    # with p_joint = 1 instead of being silently removed.
    fit2 <- withCallingHandlers({
      fit <- limma::lmFit(y[fit_indices, , drop = FALSE], design)
      limma::eBayes(limma::contrasts.fit(fit, contrast_matrix))
    }, warning = function(w) {
      model_warnings <<- c(model_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  }

  df_total <- df_residual <- rep(NA_real_, n_feature)
  if (!is.null(fit2)) {
    df_total[fit_indices] <- rep_len(fit2$df.total, length(fit_indices))
    df_residual[fit_indices] <- rep_len(fit2$df.residual, length(fit_indices))
  }

  extract_contrast <- function(name, prefix, threshold = 0) {
    beta <- se <- t_zero <- t_up <- raw_p <- lo <- hi <- rep(NA_real_, n_feature)
    p_up <- rep(1, n_feature)
    status <- ifelse(finite_input, "not_testable", "nonfinite_input")
    if (!is.null(fit2)) {
      j <- match(name, colnames(fit2$coefficients))
      beta[fit_indices] <- fit2$coefficients[, j]
      se[fit_indices] <- sqrt(fit2$s2.post) * fit2$stdev.unscaled[, j]
      valid <- finite_input & is.finite(beta) & is.finite(se) & se > 0 &
        is.finite(df_total) & df_total > 0
      t_zero[valid] <- beta[valid] / se[valid]
      t_up[valid] <- (beta[valid] - threshold) / se[valid]
      raw_p[valid] <- 2 * stats::pt(-abs(t_zero[valid]), df = df_total[valid])
      p_up[valid] <- stats::pt(t_up[valid], df = df_total[valid], lower.tail = FALSE)
      crit <- stats::qt(1 - (1 - ci_level) / 2, df = df_total[valid])
      lo[valid] <- beta[valid] - crit * se[valid]
      hi[valid] <- beta[valid] + crit * se[valid]
      status[valid] <- "tested"
    }
    # Constant rows have no observed contrast. Avoid treating QR-roundoff as
    # a tiny positive biological effect or returning NaN p values.
    beta[constant_feature] <- 0
    t_zero[constant_feature] <- 0
    raw_p[constant_feature] <- 1
    p_up[constant_feature] <- 1
    status[constant_feature] <- "constant_feature"
    finite_ci <- constant_feature & is.finite(se) & se > 0 & is.finite(df_total) & df_total > 0
    if (any(finite_ci)) {
      crit <- stats::qt(1 - (1 - ci_level) / 2, df = df_total[finite_ci])
      lo[finite_ci] <- -crit * se[finite_ci]
      hi[finite_ci] <- crit * se[finite_ci]
      t_up[finite_ci] <- -threshold / se[finite_ci]
    }
    out <- data.frame(log2fc = beta, ci_low = lo, ci_high = hi, se = se,
                      t = t_zero, p = raw_p, t_up = t_up, p_up = p_up,
                      status = status, stringsAsFactors = FALSE)
    names(out) <- paste0(prefix, "_", names(out))
    out
  }

  medium_stats <- extract_contrast(medium_name, "medium_t72_vs_t0", threshold = 0)
  rows <- lapply(communities, function(g) {
    time <- extract_contrast(paste0(g, "|t72_vs_t0"), "t72_vs_t0", threshold = test_log2_threshold)
    medium <- extract_contrast(paste0(g, "|group_vs_ctrl"), "group_vs_ctrl", threshold = test_log2_threshold)
    did <- extract_contrast(paste0(g, "|did"), "did", threshold = 0)
    status <- ifelse(!finite_input, "nonfinite_input",
                     ifelse(constant_feature, "constant_feature",
                            ifelse(time$t72_vs_t0_status == "tested" &
                                     medium$group_vs_ctrl_status == "tested", "tested", "untestable_component")))
    out <- data.frame(feature = feature_ids, microbial_group = g,
                      df_residual = df_residual, df_total = df_total,
                      test_log2_threshold = test_log2_threshold,
                      constant_feature = constant_feature,
                      test_status = status,
                      time, medium, did, medium_stats,
                      stringsAsFactors = FALSE, check.names = FALSE)
    out$p_joint <- pmax(out$t72_vs_t0_p_up, out$group_vs_ctrl_p_up)
    out$p_joint[!is.finite(out$p_joint) | out$test_status != "tested"] <- 1
    rownames(out) <- NULL
    out
  })

  finite_range <- function(x, bound) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    if (bound == "min") min(x) else max(x)
  }
  diagnostics <- data.frame(
    n_features_input = n_feature,
    n_features_finite = sum(finite_input),
    n_features_nonfinite = sum(!finite_input),
    n_features_constant = sum(constant_feature),
    n_samples = ncol(y), n_group_time_cells = ncol(design),
    n_communities = length(communities),
    residual_df_min = finite_range(df_residual, "min"),
    residual_df_max = finite_range(df_residual, "max"),
    moderated_df_min = finite_range(df_total, "min"),
    moderated_df_max = finite_range(df_total, "max"),
    prior_df_min = if (is.null(fit2) || all(is.na(fit2$df.prior))) NA_real_ else min(fit2$df.prior, na.rm = TRUE),
    prior_df_max = if (is.null(fit2) || all(is.na(fit2$df.prior))) NA_real_ else max(fit2$df.prior, na.rm = TRUE),
    test_log2_threshold = test_log2_threshold,
    limma_version = as.character(utils::packageVersion("limma")),
    model_status = if (is.null(fit2)) "no_nonconstant_finite_features" else "fitted",
    model_warnings = paste(unique(model_warnings), collapse = " | "),
    stringsAsFactors = FALSE
  )
  list(stats = do.call(rbind, rows), model_diagnostics = diagnostics)
}

run_ucsd_analysis <- function(data_dir, output_dir = file.path(data_dir, "output_joint_holm")) {
  data_dir <- normalizePath(path.expand(data_dir), mustWork = TRUE)
  output_dir <- path.expand(output_dir)
  if (!grepl("^/", output_dir)) output_dir <- file.path(getwd(), output_dir)
  if (normalizePath(output_dir, mustWork = FALSE) ==
      normalizePath(file.path(data_dir, "output"), mustWork = FALSE))
    stop("Choose a new output directory; output/ is reserved.")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir)
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(data_dir)
  op <- function(name) file.path(output_dir, name)
  required_inputs <- c("UCSD_updated_iimn_2_quant.csv", "sample_metadata.txt", "incubated_drug_info.csv",
    "mod_cos_results.tsv", "rev_cos_results.tsv", "smile_to_inchikey_output.csv", "fasst_flags_by_feature.csv")
  absent <- required_inputs[!file.exists(file.path("input", required_inputs))]
  if (length(absent)) stop("Missing input files: ", paste(absent, collapse = ", "))
  started_utc <- format(Sys.time(), tz = "UTC", format = "%Y-%m-%d %H:%M:%S UTC")
  message("Input: ", data_dir, "\nNew results: ", output_dir)


# ---------------- parameters ----------------
SPEC_FC_CUTOFF  <- 2       # specificity filter (unchanged)
FC_CUTOFF       <- 2       # minimum fold change, production and medium comparisons
LOG2FC_CUTOFF   <- log2(FC_CUTOFF)
ALPHA           <- 0.05    # Global Holm family-wise error rate, not FDR
TEST_LOG2_THRESHOLD <- 0   # Directional positive-change test; observed FC cutoff is separate
LOG_OFFSET      <- 1000    # Added to EVERY peak area; not flooring or imputation
DETECTION_THRESHOLD <- 1000 # Descriptive count only; separate from the offset
CI_LEVEL        <- 0.95
COMMUNITIES     <- paste0("Group", 1:4)
MEDIUM          <- "Control"

# ---------------- load inputs ----------------
inchi <- read.csv("input/smile_to_inchikey_output.csv")

# incubated_drug_info.csv starts with a UTF-8 byte-order mark; without
# fileEncoding the first column is read as "X...Drug.mix".
incubated_drug <- read.csv("input/incubated_drug_info.csv", fileEncoding = "UTF-8-BOM")
incubated_drug$split_inchikey <- sub("-.*$", "", incubated_drug$inchikey)

feature <- read.csv("input/UCSD_updated_iimn_2_quant.csv")
sample_metadata <- read.csv("input/sample_metadata.txt", sep = "\t")
sample_metadata_drug <- sample_metadata[!is.na(sample_metadata$ATTRIBUTE_drug_mixture), ]

feature_filtered <- feature %>%
  column_to_rownames("row.ID") %>%
  dplyr::select(contains(".mzML"))
colnames(feature_filtered) <- sub("\\.Peak\\.area$", "", colnames(feature_filtered))

if (anyDuplicated(rownames(feature_filtered))) stop("Duplicate feature IDs.")
if (anyDuplicated(colnames(feature_filtered))) stop("Duplicate peak-area sample columns.")
if (anyNA(sample_metadata_drug$filename) || anyDuplicated(sample_metadata_drug$filename))
  stop("Missing or duplicate filenames in screening metadata.")
missing_samples <- setdiff(sample_metadata_drug$filename, colnames(feature_filtered))
if (length(missing_samples)) stop("Metadata samples missing from feature table: ", paste(missing_samples, collapse = ", "))
if (anyNA(sample_metadata_drug$ATTRIBUTE_groups) || anyNA(sample_metadata_drug$ATTRIBUTE_time))
  stop("Missing community or time labels.")
feature_filtered <- feature_filtered %>%
  dplyr::select(all_of(sample_metadata_drug$filename))
mat <- as.matrix(feature_filtered); mode(mat) <- "numeric"
if (any(!is.finite(mat)) || any(mat < 0)) stop("Resolve nonfinite, missing or negative peak areas explicitly before analysis.")

# design check: every mixture x group x time must have 3 replicates
design_check <- sample_metadata_drug %>%
  dplyr::count(ATTRIBUTE_drug_mixture, ATTRIBUTE_groups, ATTRIBUTE_time)
expected_grid <- expand.grid(
  ATTRIBUTE_drug_mixture = sort(unique(sample_metadata_drug$ATTRIBUTE_drug_mixture)),
  ATTRIBUTE_groups = c(COMMUNITIES, MEDIUM), ATTRIBUTE_time = c(0, 72), stringsAsFactors = FALSE)
grid_keys <- c("ATTRIBUTE_drug_mixture", "ATTRIBUTE_groups", "ATTRIBUTE_time")
if (nrow(dplyr::anti_join(expected_grid, design_check, by = grid_keys)) ||
    nrow(dplyr::anti_join(design_check, expected_grid, by = grid_keys)) || any(design_check$n != 3))
  stop("Each expected mixture x community/control x time cell must contain exactly three wells.")
write.csv(design_check, op("UCSD_design_check.csv"), row.names = FALSE)
N_REP <- 3

sample_annot <- sample_metadata_drug %>%
  dplyr::transmute(filename,
                   drug_group      = ATTRIBUTE_drug_mixture,
                   microbial_group = ATTRIBUTE_groups,
                   sample_type     = ifelse(ATTRIBUTE_groups == MEDIUM, "medium_only", "culture"),
                   time_h          = ATTRIBUTE_time,
                   well            = well_from_filename(filename)) %>%
  dplyr::group_by(drug_group, microbial_group, time_h) %>%
  dplyr::mutate(replicate = rank(well, ties.method = "first")) %>%
  dplyr::ungroup()

funnel <- list()
add_funnel <- function(step, description, unit, criterion, n_community_level = NA,
                       n_pairs = NA, n_features = NA, n_drugs = NA, n_connectivity_pairs = NA, n_connectivities = NA) {
  funnel[[length(funnel) + 1]] <<- data.frame(
    step, description, unit, criterion, n_community_level, n_pairs, n_features, n_drugs, n_connectivity_pairs, n_connectivities,
    stringsAsFactors = FALSE)
}

add_funnel(1, "Features in the MZmine quantification table", "features", "both",
           n_features = nrow(mat))


# ---------------- Full-feature models BEFORE any specificity selection ----------------
mixes_tested <- sort(unique(sample_annot$drug_group))
expected_joint_family <- nrow(mat) * length(mixes_tested) * length(COMMUNITIES)
per_mix <- lapply(mixes_tested, function(d) {
  message("Fitting all ", nrow(mat), " features for ", d)
  sa <- sample_annot %>% dplyr::filter(drug_group == d)
  y <- log2(mat[, sa$filename, drop = FALSE] + LOG_OFFSET)
  grp <- factor(paste0(sa$microbial_group, "_T", sa$time_h))
  fit <- run_full_mix_statistics(y, grp, communities = COMMUNITIES, ref = MEDIUM,
                                 ci_level = CI_LEVEL, test_log2_threshold = TEST_LOG2_THRESHOLD)
  fit$stats$drug_group <- d
  fit$model_diagnostics$drug_group <- d
  fit
})
stat_all <- dplyr::bind_rows(lapply(per_mix, `[[`, "stats"))
model_diagnostics <- dplyr::bind_rows(lapply(per_mix, `[[`, "model_diagnostics"))
rm(per_mix)
invisible(gc())
stopifnot(nrow(stat_all) == expected_joint_family,
          !anyDuplicated(stat_all[c("feature", "drug_group", "microbial_group")]),
          all(is.finite(stat_all$p_joint)), all(stat_all$p_joint >= 0 & stat_all$p_joint <= 1))
# ONE global correction, not per mixture, community, drug or component contrast.
stat_all$p_joint_holm <- p.adjust(stat_all$p_joint, method = "holm")
stat_all$holm_family_size <- expected_joint_family
stat_all$pass_joint_holm <- stat_all$test_status == "tested" & stat_all$p_joint_holm < ALPHA
stat_all$pass_time_observed_fc <- dplyr::coalesce(stat_all$t72_vs_t0_log2fc >= LOG2FC_CUTOFF, FALSE)
stat_all$pass_medium_observed_fc <- dplyr::coalesce(stat_all$group_vs_ctrl_log2fc >= LOG2FC_CUTOFF, FALSE)
stat_all$pass_joint_and_effect <- stat_all$pass_joint_holm &
  stat_all$pass_time_observed_fc & stat_all$pass_medium_observed_fc
write.csv(model_diagnostics, op("UCSD_model_diagnostics.csv"), row.names = FALSE)
family_counts <- function(flag) {
  s <- stat_all[flag %in% TRUE, ]
  data.frame(n_community_level = nrow(s),
             n_pairs = nrow(dplyr::distinct(s, feature, drug_group)),
             n_features = dplyr::n_distinct(s$feature))
}
joint_family_summary <- dplyr::bind_rows(
  cbind(data.frame(criterion = "full_joint_family"), family_counts(rep(TRUE, nrow(stat_all)))),
  cbind(data.frame(criterion = "joint_Holm_significant"), family_counts(stat_all$pass_joint_holm)),
  cbind(data.frame(criterion = "joint_Holm_and_observed_effects"), family_counts(stat_all$pass_joint_and_effect)))
write.csv(joint_family_summary, op("UCSD_joint_family_summary.csv"), row.names = FALSE)
message("Global Holm family: ", format(expected_joint_family, big.mark = ","), " joint hypotheses")
message("Writing compressed full-family p values and effects")
readr::write_csv(stat_all %>%
  dplyr::select(feature, drug_group, microbial_group, test_status, df_total,
                test_log2_threshold, t72_vs_t0_log2fc, group_vs_ctrl_log2fc,
                t72_vs_t0_p, group_vs_ctrl_p, t72_vs_t0_p_up, group_vs_ctrl_p_up,
                p_joint, p_joint_holm, holm_family_size, pass_joint_holm,
                pass_time_observed_fc, pass_medium_observed_fc, pass_joint_and_effect),
  op("UCSD_joint_tests_all_features.csv.gz"), na = "NA")


# ---------------- Specificity prioritization AFTER global Holm ----------------
spec_map <- sample_metadata_drug %>%
  dplyr::transmute(filename, drug = ATTRIBUTE_drug_mixture)

specificity_tbl <- compute_specificity(mat, spec_map, fc_cutoff = SPEC_FC_CUTOFF)

feature_filter_table <- specificity_tbl %>%
  dplyr::filter(pass_specificity)
message(sprintf("UCSD: %d features pass specificity (across %d drug_groups)",
                length(unique(feature_filter_table$feature)),
                length(mixes_tested)))

add_funnel(2, "Feature x mixture pairs evaluated for specificity", "feature-mixture pairs",
           "both", n_pairs = nrow(specificity_tbl), n_features = nrow(mat))
add_funnel(3, sprintf("Pass specificity (mean in mixture > %g x mean in the other mixtures)",
                      SPEC_FC_CUTOFF),
           "feature-mixture pairs", "both",
           n_pairs = nrow(feature_filter_table),
           n_features = length(unique(feature_filter_table$feature)))

# ---------------- 2a. fold-change-only control blocks -------
metadata_72 <- sample_metadata %>% dplyr::filter(ATTRIBUTE_time == 72)

group_pairs <- metadata_72 %>%
  dplyr::filter(filename %in% colnames(mat),
                ATTRIBUTE_drug_mixture %in% mixes_tested) %>%
  dplyr::distinct(ATTRIBUTE_drug_mixture, ATTRIBUTE_groups) %>%
  dplyr::filter(ATTRIBUTE_groups != MEDIUM)

group_vs_ctrl_per_microbe <- purrr::map_dfr(seq_len(nrow(group_pairs)), function(i) {
  drug_g <- group_pairs$ATTRIBUTE_drug_mixture[i]
  mic_g  <- group_pairs$ATTRIBUTE_groups[i]
  s_cols <- metadata_72$filename[metadata_72$ATTRIBUTE_drug_mixture == drug_g &
                                   metadata_72$ATTRIBUTE_groups == mic_g]
  c_cols <- metadata_72$filename[metadata_72$ATTRIBUTE_drug_mixture == drug_g &
                                   metadata_72$ATTRIBUTE_groups == MEDIUM]
  blk <- compute_control_block(mat, s_cols, c_cols, prefix = "group_vs_ctrl")
  data.frame(feature = rownames(mat), drug_group = drug_g, microbial_group = mic_g,
             blk, stringsAsFactors = FALSE)
})

feature_filter_table <- feature_filter_table %>%
  dplyr::mutate(feature = as.character(feature)) %>%
  dplyr::inner_join(group_vs_ctrl_per_microbe %>% dplyr::mutate(feature = as.character(feature)),
                    by = c("feature", "drug_group"))

t_pairs <- sample_metadata %>%
  dplyr::filter(filename %in% colnames(mat),
                ATTRIBUTE_drug_mixture %in% mixes_tested,
                ATTRIBUTE_groups != MEDIUM) %>%
  dplyr::distinct(ATTRIBUTE_drug_mixture, ATTRIBUTE_groups)

t72_vs_t0_per_microbe <- purrr::map_dfr(seq_len(nrow(t_pairs)), function(i) {
  drug_g <- t_pairs$ATTRIBUTE_drug_mixture[i]
  mic_g  <- t_pairs$ATTRIBUTE_groups[i]
  s_cols <- sample_metadata$filename[sample_metadata$ATTRIBUTE_drug_mixture == drug_g &
                                       sample_metadata$ATTRIBUTE_groups == mic_g &
                                       sample_metadata$ATTRIBUTE_time == 72]
  c_cols <- sample_metadata$filename[sample_metadata$ATTRIBUTE_drug_mixture == drug_g &
                                       sample_metadata$ATTRIBUTE_groups == mic_g &
                                       sample_metadata$ATTRIBUTE_time == 0]
  blk <- compute_control_block(mat, s_cols, c_cols, prefix = "t72_vs_t0")
  data.frame(feature = rownames(mat), drug_group = drug_g, microbial_group = mic_g,
             blk, stringsAsFactors = FALSE)
})

feature_filter_table <- feature_filter_table %>%
  dplyr::left_join(t72_vs_t0_per_microbe %>% dplyr::mutate(feature = as.character(feature)),
                   by = c("feature", "drug_group", "microbial_group")) %>%
  dplyr::rename(pass_group_vs_ctrl_fc_only = pass_group_vs_ctrl,
                pass_t72_vs_t0_fc_only     = pass_t72_vs_t0) %>%
  # the literal criterion the reviewer quoted: 72 h mean > 0 h mean, no threshold
  dplyr::mutate(literal_t72_gt_t0 = t72_vs_t0_mean_sample > t72_vs_t0_mean_control)


# Attach the already globally adjusted results to ALL specificity-passing
# features. Parent-drug discovery must not be restricted to significant features.
spec_pairs <- feature_filter_table %>% dplyr::distinct(feature, drug_group)
det_comm <- purrr::map_dfr(mixes_tested, function(d) {
  sa <- sample_annot %>% dplyr::filter(drug_group == d)
  feats <- spec_pairs$feature[spec_pairs$drug_group == d]
  if (!length(feats)) return(data.frame(feature = character(), drug_group = character(),
    microbial_group = character(), n_detected_culture_t0 = integer(), n_detected_culture_t72 = integer()))
  purrr::map_dfr(COMMUNITIES, function(g) {
    cols <- function(t) sa$filename[sa$microbial_group == g & sa$time_h == t]
    data.frame(feature = feats, drug_group = d, microbial_group = g,
      n_detected_culture_t0 = n_detected(mat[feats, , drop = FALSE], cols(0), DETECTION_THRESHOLD),
      n_detected_culture_t72 = n_detected(mat[feats, , drop = FALSE], cols(72), DETECTION_THRESHOLD))
  })
})
det_mix <- purrr::map_dfr(mixes_tested, function(d) {
  sa <- sample_annot %>% dplyr::filter(drug_group == d)
  feats <- spec_pairs$feature[spec_pairs$drug_group == d]
  if (!length(feats)) return(data.frame(feature = character(), drug_group = character(),
    medium_t0_mean = numeric(), medium_t72_mean = numeric(),
    n_detected_medium_t0 = integer(), n_detected_medium_t72 = integer()))
  cols <- function(t) sa$filename[sa$microbial_group == MEDIUM & sa$time_h == t]
  data.frame(feature = feats, drug_group = d,
    medium_t0_mean = rowMeans(mat[feats, cols(0), drop = FALSE]),
    medium_t72_mean = rowMeans(mat[feats, cols(72), drop = FALSE]),
    n_detected_medium_t0 = n_detected(mat[feats, , drop = FALSE], cols(0), DETECTION_THRESHOLD),
    n_detected_medium_t72 = n_detected(mat[feats, , drop = FALSE], cols(72), DETECTION_THRESHOLD))
})
new_stats <- stat_all %>%
  dplyr::semi_join(spec_pairs, by = c("feature", "drug_group")) %>%
  dplyr::left_join(det_comm, by = c("feature", "drug_group", "microbial_group")) %>%
  dplyr::left_join(det_mix, by = c("feature", "drug_group")) %>%
  dplyr::mutate(
    medium_to_culture_ratio_t72 = 2^(-group_vs_ctrl_log2fc),
    medium_effect_disqualified = !pass_medium_observed_fc,
    joint_statistical_failure = !pass_joint_holm,
    medium_effect_reason = ifelse(pass_medium_observed_fc, NA_character_,
      "Observed culture/medium offset-geometric-mean ratio below cutoff or undefined"),
    joint_failure_reason = ifelse(pass_joint_holm, NA_character_,
      ifelse(test_status == "tested", "Joint Holm-adjusted p does not meet alpha", test_status)))
feature_filter_table <- feature_filter_table %>%
  dplyr::left_join(new_stats, by = c("feature", "drug_group", "microbial_group"),
                   relationship = "one-to-one")
stopifnot(!anyNA(feature_filter_table$p_joint_holm))
rm(stat_all, new_stats, det_comm, det_mix)
invisible(gc())


# ---------------- 3. feature descriptors and selected-family reporting ----------------
feature_mz <- feature %>% dplyr::transmute(feature = as.character(row.ID),
  feature_mz = row.m.z, qry_RT = row.retention.time, ion_form = best.ion)
feature_filter_table <- feature_filter_table %>%
  dplyr::left_join(feature_mz, by = "feature", relationship = "many-to-one")
screen <- feature_filter_table
# This compact rich table is the specificity-passing subset. The compressed
# UCSD_joint_tests_all_features.csv.gz above contains the COMPLETE Holm family.
write.csv(screen %>% dplyr::mutate(culture_t0_mean = t72_vs_t0_mean_control,
                                  culture_t72_mean = t72_vs_t0_mean_sample),
           op("UCSD_screenwide_statistics.csv"), row.names = FALSE)
count_screen <- function(flag) {
  s <- screen[flag %in% TRUE, ]
  list(n_community_level = nrow(s), n_pairs = nrow(dplyr::distinct(s, feature, drug_group)),
       n_features = dplyr::n_distinct(s$feature))
}
add_screen_step <- function(step, description, criterion, flag) {
  k <- count_screen(flag)
  add_funnel(step, description, "feature-mixture-community cases; pairs = feature-mixture",
             criterion, k$n_community_level, k$n_pairs, k$n_features)
}
for (j in seq_len(nrow(joint_family_summary))) {
  r <- joint_family_summary[j, ]
  add_funnel(3 + j / 10, paste("Full unfiltered family:", r$criterion),
    "feature-mixture-community cases; pairs = feature-mixture", "global_joint_holm",
    r$n_community_level, r$n_pairs, r$n_features)
}
add_funnel(4, "Specificity-passing community cases (reported AFTER global correction)",
  "feature-mixture-community cases; pairs = feature-mixture", "both",
  n_community_level = nrow(screen), n_pairs = nrow(spec_pairs),
  n_features = dplyr::n_distinct(screen$feature))
add_screen_step(5, "Reference only: raw mean72 > mean0, within specificity subset", "literal", screen$literal_t72_gt_t0)
add_screen_step(6, "Joint Holm significance, within specificity subset", "joint_holm", screen$pass_joint_holm)
add_screen_step(7, "Both observed offset-scale fold changes >= cutoff, within specificity subset", "effect_only",
  screen$pass_time_observed_fc & screen$pass_medium_observed_fc)
add_screen_step(8, "Joint Holm AND both observed effect cutoffs in SAME community", "joint_holm", screen$pass_joint_and_effect)
add_screen_step(8, "Raw-mean (+1) temporal AND medium fold-change gates", "fold_change_only",
  screen$pass_t72_vs_t0_fc_only & screen$pass_group_vs_ctrl_fc_only)


# ---------------- 4. lookups for the metab_vs_parent check (unchanged) ----------------
drug_inchi_to_name <- incubated_drug %>%
  dplyr::transmute(Drug.mix,
                   split_inchikey = as.character(split_inchikey),
                   drug_name = as.character(input_name))

feature_t72_vs_t0_fc_lookup <- t72_vs_t0_per_microbe %>%
  dplyr::transmute(feature = as.character(feature),
                   drug_group = as.character(drug_group),
                   microbial_group,
                   t72_vs_t0_fc_lookup = t72_vs_t0_fc)

# ---------------- 5. MS/MS search results (unchanged) ----------------
mod_cos <- read.csv("input/mod_cos_results.tsv", sep = "\t"); mod_cos$algo <- "mod_cos"
rev_cos <- read.csv("input/rev_cos_results.tsv", sep = "\t"); rev_cos$algo <- "rev_cos"

UCSD_search_results_simple <- bind_rows(mod_cos, rev_cos) %>%
  dplyr::mutate(qry_id = as.character(qry_id)) %>%
  dplyr::left_join(inchi %>% dplyr::transmute(smiles, split_inchikey = inchikey_conn),
                   by = c("ref_smiles" = "smiles")) %>%
  dplyr::group_by(qry_id, split_inchikey, algo) %>%
  dplyr::slice_max(score, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::inner_join(feature_filter_table, by = c("qry_id" = "feature"),
                    relationship = "many-to-many") %>%
  dplyr::inner_join(
    drug_inchi_to_name %>% dplyr::transmute(drug_group = Drug.mix, split_inchikey, drug_name),
    by = c("drug_group", "split_inchikey"))

UCSD_search_results_simple <- annotate_carbon_isotopes(UCSD_search_results_simple,
                                                       group_col = "ref_name") %>%
  dplyr::filter(!is.na(ion_form), ion_form != "carbon isotopes") # preserves supplied exclusion of missing ion forms

UCSD_search_results_simple <- UCSD_search_results_simple %>%
  attach_delta_mass(incubated_drug %>%
                      dplyr::transmute(split_inchikey = as.character(split_inchikey),
                                       drug_mono_mass = monoisotopic_mass))

# ---------------- 6. parent features, adduct check, metab_vs_parent (unchanged) ----------
feature_corr <- feature %>%
  dplyr::transmute(feature    = as.character(row.ID),
                   feat_mz    = row.m.z,
                   feat_rt    = row.retention.time,
                   corr_group = dplyr::na_if(as.character(correlation.group.ID), ""))

parent_feats <- UCSD_search_results_simple %>%
  dplyr::filter(!is.na(delta_mass), abs(delta_mass) < 0.01) %>%
  dplyr::distinct(drug_name, feature = qry_id) %>%
  dplyr::left_join(feature_corr, by = "feature")
parent_feats_dup <- purrr::map_dfr(seq_len(nrow(parent_feats)), function(i) {
  pm <- parent_feats$feat_mz[i]; pr <- parent_feats$feat_rt[i]
  if (is.na(pm) || is.na(pr)) return(NULL)
  feature_corr %>%
    dplyr::filter(abs(feat_mz - pm) <= 0.005, abs(feat_rt - pr) <= 0.2) %>%
    dplyr::transmute(drug_name = parent_feats$drug_name[i], feature, corr_group)
})
if (!ncol(parent_feats_dup)) parent_feats_dup <- parent_feats[0, c("drug_name", "feature", "corr_group")]
parent_feats_all <- dplyr::bind_rows(
    parent_feats     %>% dplyr::select(drug_name, feature, corr_group),
    parent_feats_dup %>% dplyr::select(drug_name, feature, corr_group)
  ) %>% dplyr::distinct()

parent_corr_groups <- parent_feats_all %>%
  dplyr::filter(!is.na(corr_group)) %>%
  dplyr::distinct(drug_name, corr_group)

drug_mix_map <- incubated_drug %>%
  dplyr::transmute(drug_name = as.character(input_name), drug_group = Drug.mix)
confident_parent_drug_features <- purrr::map_dfr(unique(parent_feats_all$drug_name), function(dn) {
  feats <- intersect(unique(parent_feats_all$feature[parent_feats_all$drug_name == dn]),
                     rownames(mat))
  mixes <- drug_mix_map$drug_group[drug_mix_map$drug_name == dn]
  samps <- intersect(sample_metadata_drug$filename[sample_metadata_drug$ATTRIBUTE_drug_mixture %in% mixes],
                     colnames(mat))
  if (length(feats) == 0 || length(samps) == 0) return(NULL)
  peak <- rowMeans(mat[feats, samps, drop = FALSE], na.rm = TRUE)
  if (all(is.na(peak))) return(NULL)
  data.frame(parent_drug = dn, parent_feature = feats[which.max(peak)],
             stringsAsFactors = FALSE)
})
if (!ncol(confident_parent_drug_features)) confident_parent_drug_features <- data.frame(parent_drug = character(), parent_feature = character())
message(sprintf("UCSD: %d drugs have a parent feature (from search results)",
                nrow(confident_parent_drug_features)))

UCSD_search_results_simple <- UCSD_search_results_simple %>%
  dplyr::left_join(feature_corr %>% dplyr::transmute(qry_id = feature,
                                                     potential_adduct_corr_group = corr_group),
                   by = "qry_id") %>%
  dplyr::left_join(parent_corr_groups %>% dplyr::mutate(parent_grp_hit = TRUE),
                   by = c("drug_name", "potential_adduct_corr_group" = "corr_group"),
                   na_matches = "never") %>%
  dplyr::left_join(confident_parent_drug_features, by = c("drug_name" = "parent_drug")) %>%
  dplyr::left_join(feature_t72_vs_t0_fc_lookup,
                   by = c("parent_feature" = "feature", "drug_group", "microbial_group")) %>%
  dplyr::mutate(
    pass_potential_adduct     = is.na(parent_grp_hit),
    metab_vs_parent_metab_fc  = t72_vs_t0_fc,
    metab_vs_parent_parent_fc = t72_vs_t0_fc_lookup,
    pass_metab_vs_parent      = is.na(parent_feature) |
                                metab_vs_parent_metab_fc > 2 * metab_vs_parent_parent_fc,
    # Fold-change-only criterion
    PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY = dplyr::coalesce(pass_group_vs_ctrl_fc_only, FALSE) &
                                        dplyr::coalesce(pass_t72_vs_t0_fc_only, FALSE) &
                                        dplyr::coalesce(pass_metab_vs_parent, FALSE) &
                                        dplyr::coalesce(pass_potential_adduct, FALSE),
    # Joint Holm: global joint Holm plus observed effects; no candidate-list FDR claim
    PASS_MICROBIAL_CANDIDATE = pass_joint_holm & dplyr::coalesce(pass_medium_observed_fc, FALSE) &
                               dplyr::coalesce(pass_time_observed_fc, FALSE) &
                               dplyr::coalesce(pass_metab_vs_parent, FALSE) &
                               dplyr::coalesce(pass_potential_adduct, FALSE)
  ) %>%
  dplyr::select(-parent_grp_hit, -t72_vs_t0_fc_lookup)
message(sprintf("UCSD: %d / %d rows share a correlation group with the matched drug's parent feature",
                sum(!UCSD_search_results_simple$pass_potential_adduct),
                nrow(UCSD_search_results_simple)))

# ---------------- 7. FASST flags (precomputed lookup, same logic as attach_fasst_flags) -----
fasst_lookup <- read.csv("input/fasst_flags_by_feature.csv", colClasses = c(qry_id = "character"))
human_known  <- !all(is.na(fasst_lookup$fasst_human_match))
UCSD_search_results_simple <- UCSD_search_results_simple %>%
  dplyr::left_join(fasst_lookup, by = "qry_id") %>%
  dplyr::mutate(fasst_match       = dplyr::coalesce(fasst_match, FALSE),
                fasst_human_match = if (human_known) dplyr::coalesce(fasst_human_match, FALSE)
                                    else NA)

res <- UCSD_search_results_simple %>%
  dplyr::mutate(culture_t0_mean  = t72_vs_t0_mean_control,   # readable aliases
                culture_t72_mean = t72_vs_t0_mean_sample) %>%
  dplyr::relocate(PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY, PASS_MICROBIAL_CANDIDATE,
                  fasst_match, fasst_human_match, .after = dplyr::last_col())

# ---------------- 8. funnel after MS/MS annotation ----------------
count_msms <- function(flag) {
  s <- res[flag %in% TRUE, ]
  list(n_community_level = nrow(dplyr::distinct(s, qry_id, drug_group, drug_name, microbial_group)),
       n_pairs    = nrow(dplyr::distinct(s, qry_id, drug_group, drug_name)),
       n_connectivity_pairs = nrow(dplyr::distinct(s, qry_id, drug_group, split_inchikey)),
       n_connectivities = dplyr::n_distinct(s$split_inchikey),
       n_features = length(unique(s$qry_id)),
       n_drugs    = length(unique(s$drug_name)))
}
add_msms_step <- function(step, description, criterion, flag) {
  k <- count_msms(flag)
  add_funnel(step, description,
             "feature-mixture-drug_name-community; pairs = feature-mixture-drug_name", criterion,
             k$n_community_level, k$n_pairs, k$n_features, k$n_drugs,
             k$n_connectivity_pairs, k$n_connectivities)
}
ok <- function(x) dplyr::coalesce(x, FALSE)
holm_ctrl  <- ok(res$pass_joint_holm) & ok(res$pass_time_observed_fc) & ok(res$pass_medium_observed_fc)
fc_ctrl <- ok(res$pass_t72_vs_t0_fc_only) & ok(res$pass_group_vs_ctrl_fc_only)

add_msms_step(9, "MS/MS match to a drug in the same mixture (specificity passed, isotopes removed)",
              "both", rep(TRUE, nrow(res)))
add_msms_step(10, "+ joint Holm and both observed effects in the same community", "joint_holm", holm_ctrl)
add_msms_step(10, "+ raw-mean (+1) temporal and medium fold-change gates", "fold_change_only", fc_ctrl)
add_msms_step(11, "+ parent-tracking rule when a parent is identified (missing parent does not exclude)",
              "joint_holm", holm_ctrl & ok(res$pass_metab_vs_parent))
add_msms_step(11, "+ parent-tracking rule when a parent is identified (missing parent does not exclude)",
              "fold_change_only", fc_ctrl & ok(res$pass_metab_vs_parent))
add_msms_step(12, "+ potential-adduct heuristic = FINAL CANDIDATES",
              "joint_holm", res$PASS_MICROBIAL_CANDIDATE)
add_msms_step(12, "+ potential-adduct heuristic = FINAL CANDIDATES",
              "fold_change_only", res$PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY)
add_msms_step(13, "of which matched to enalapril", "joint_holm",
              res$PASS_MICROBIAL_CANDIDATE & res$drug_name == "Enalapril")
add_msms_step(13, "of which matched to enalapril", "fold_change_only",
              res$PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY & res$drug_name == "Enalapril")

funnel_df <- dplyr::bind_rows(funnel)
write.csv(funnel_df, op("UCSD_screen_funnel.csv"), row.names = FALSE)

drug_related_inchi <- res %>% dplyr::distinct(qry_id, split_inchikey) %>%
  dplyr::pull(split_inchikey) %>% unique()
microbial_inchi <- res %>% dplyr::filter(PASS_MICROBIAL_CANDIDATE) %>%
  dplyr::distinct(qry_id, split_inchikey) %>% dplyr::pull(split_inchikey) %>% unique()
message(sprintf("UCSD: drug-related split_inchikeys = %d ; microbial-candidate split_inchikeys = %d",
                length(drug_related_inchi), length(microbial_inchi)))

# ---------------- 9. main output ----------------
write.csv(res, op("UCSD_filtered_matches_joint_holm.csv"), row.names = FALSE)

# ---------------- 10. candidates per drug ----------------
per_drug <- incubated_drug %>%
  dplyr::transmute(drug_group = Drug.mix, drug_name = as.character(input_name)) %>%
  dplyr::left_join(
    res %>%
      dplyr::group_by(drug_group, drug_name) %>%
      dplyr::summarise(
        n_msms_matched_features   = dplyr::n_distinct(qry_id),
        n_candidates_joint_holm      = dplyr::n_distinct(qry_id[PASS_MICROBIAL_CANDIDATE]),
        n_candidates_fold_change_only     = dplyr::n_distinct(qry_id[PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY]),
        candidate_features_joint_holm  = paste(sort(unique(qry_id[PASS_MICROBIAL_CANDIDATE])), collapse = ";"),
        communities_joint_holm         = paste(sort(unique(microbial_group[PASS_MICROBIAL_CANDIDATE])), collapse = ";"),
        candidate_features_fold_change_only = paste(sort(unique(qry_id[PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY])), collapse = ";"),
        .groups = "drop"),
    by = c("drug_group", "drug_name")) %>%
  dplyr::mutate(dplyr::across(dplyr::starts_with("n_"), ~ dplyr::coalesce(.x, 0L))) %>%
  dplyr::arrange(drug_group, drug_name)
write.csv(per_drug, op("UCSD_candidates_per_drug.csv"), row.names = FALSE)

# ---------------- 11. replicate-level values ----------------
make_replicates_long <- function(pairs) {
  pairs <- dplyr::distinct(pairs, feature, drug_group)
  if (!nrow(pairs)) return(empty_replicates())
  feats_by_mix <- split(pairs$feature, pairs$drug_group)
  dplyr::bind_rows(lapply(names(feats_by_mix), function(d) {
    feats <- feats_by_mix[[d]]
    sa <- sample_annot %>% dplyr::filter(drug_group == d)
    m  <- mat[feats, sa$filename, drop = FALSE]
    data.frame(feature  = rep(rownames(m), times = ncol(m)),
               filename = rep(colnames(m), each = nrow(m)),
               peak_area = as.vector(m),
               stringsAsFactors = FALSE) %>%
      dplyr::left_join(sa, by = "filename")
  })) %>%
    dplyr::mutate(log2_area_plus_offset = log2(peak_area + LOG_OFFSET),
                  detected = peak_area > DETECTION_THRESHOLD) %>%
    dplyr::select(feature, drug_group, microbial_group, sample_type, time_h,
                  replicate, well, filename, peak_area, log2_area_plus_offset, detected) %>%
    dplyr::arrange(drug_group, feature, sample_type, microbial_group, time_h, replicate)
}

cand_pairs <- res %>%
  dplyr::filter(PASS_MICROBIAL_CANDIDATE | PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY) %>%
  dplyr::group_by(feature = qry_id, drug_group) %>%
  dplyr::summarise(
    drug_name = paste(sort(unique(drug_name)), collapse = ";"),
    candidate_communities_joint_holm  = paste(sort(unique(microbial_group[PASS_MICROBIAL_CANDIDATE])), collapse = ";"),
    candidate_communities_fold_change_only = paste(sort(unique(microbial_group[PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY])), collapse = ";"),
    .groups = "drop")
cand_reps <- make_replicates_long(cand_pairs) %>%
  dplyr::left_join(cand_pairs, by = c("feature", "drug_group")) %>%
  dplyr::relocate(drug_name, candidate_communities_joint_holm, candidate_communities_fold_change_only,
                  .after = drug_group)
write.csv(cand_reps, op("UCSD_candidate_replicates_long.csv"), row.names = FALSE)

# ---------------- 12. fold-change-only criterion vs joint Holm ----------------
method_comparison <- res %>%
  dplyr::filter(PASS_MICROBIAL_CANDIDATE | PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY) %>%
  dplyr::group_by(qry_id, split_inchikey, drug_name, drug_group, microbial_group) %>%
  dplyr::summarise(dplyr::across(c(delta_mass, culture_t0_mean, culture_t72_mean, medium_t72_mean,
    t72_vs_t0_log2fc, group_vs_ctrl_log2fc, t72_vs_t0_p_up, group_vs_ctrl_p_up,
    p_joint, p_joint_holm, test_status, pass_joint_holm, pass_time_observed_fc,
    pass_medium_observed_fc, pass_metab_vs_parent, pass_potential_adduct,
    medium_to_culture_ratio_t72), dplyr::first),
    fold_change_only = any(PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY), joint_holm = any(PASS_MICROBIAL_CANDIDATE),
    .groups = "drop") %>%
  dplyr::mutate(status = dplyr::case_when(fold_change_only & joint_holm ~ "candidate in both",
    fold_change_only ~ "fold-change only", TRUE ~ "joint Holm only"))
method_comparison$reason_failed_joint_holm <- vapply(seq_len(nrow(method_comparison)), function(i) {
  if (method_comparison$joint_holm[i]) return(NA_character_)
  reasons <- c(if (!method_comparison$pass_joint_holm[i]) "joint Holm significance not met",
    if (!method_comparison$pass_time_observed_fc[i]) "observed temporal effect cutoff not met",
    if (!method_comparison$pass_medium_observed_fc[i]) "observed culture/medium effect cutoff not met",
    if (!ok(method_comparison$pass_metab_vs_parent[i])) "parent-tracking heuristic not met",
    if (!ok(method_comparison$pass_potential_adduct[i])) "potential-adduct heuristic not met")
  paste(reasons, collapse = "; ")
}, character(1))
write.csv(method_comparison, op("UCSD_method_comparison.csv"), row.names = FALSE)


# ---------------- 13. enalapril (Figure 3) ----------------
enal_stats <- res %>%
  dplyr::filter(drug_name == "Enalapril") %>%
  dplyr::group_by(qry_id, drug_group, microbial_group) %>%
  dplyr::summarise(
    algos = paste(sort(unique(algo)), collapse = ";"),
    best_score = if (any(is.finite(score))) max(score[is.finite(score)]) else NA_real_,
    dplyr::across(c(ref_name, feature_mz, qry_RT, ion_form, delta_mass,
                    df_total, df_residual, test_status, test_log2_threshold,
                    p_joint, p_joint_holm, holm_family_size, pass_joint_holm,
                    culture_t0_mean, culture_t72_mean,
                    medium_t0_mean, medium_t72_mean,
                    n_detected_culture_t0, n_detected_culture_t72,
                    n_detected_medium_t0, n_detected_medium_t72,
                    t72_vs_t0_log2fc, t72_vs_t0_ci_low, t72_vs_t0_ci_high,
                    t72_vs_t0_t, t72_vs_t0_p, t72_vs_t0_p_up, pass_time_observed_fc,
                    group_vs_ctrl_log2fc, group_vs_ctrl_ci_low, group_vs_ctrl_ci_high,
                    group_vs_ctrl_t, group_vs_ctrl_p, group_vs_ctrl_p_up, pass_medium_observed_fc,
                    medium_to_culture_ratio_t72, medium_effect_reason,
                    did_log2fc, did_ci_low, did_ci_high, did_p,
                    medium_t72_vs_t0_log2fc, medium_t72_vs_t0_ci_low, medium_t72_vs_t0_ci_high,
                    medium_t72_vs_t0_p,
                    pass_metab_vs_parent, pass_potential_adduct,
                    PASS_MICROBIAL_CANDIDATE_FOLD_CHANGE_ONLY, PASS_MICROBIAL_CANDIDATE), dplyr::first),
    .groups = "drop") %>%
  dplyr::mutate(df_total_moderated_t = df_total,
                test = "Primary: two one-sided positive-effect moderated tests, maximum raw p, global joint Holm; supplementary p columns: ordinary two-sided zero-effect tests",
                multiplicity = sprintf("Global Holm FWER across all %d joint feature-mixture-community hypotheses", expected_joint_family)) %>%
  dplyr::arrange(dplyr::desc(PASS_MICROBIAL_CANDIDATE), delta_mass, qry_id, microbial_group)
write.csv(enal_stats, op("UCSD_enalapril_figure3_stats.csv"), row.names = FALSE)

enal_reps <- make_replicates_long(enal_stats %>% dplyr::transmute(feature = qry_id, drug_group)) %>%
  dplyr::left_join(enal_stats %>% dplyr::distinct(feature = qry_id, delta_mass), by = "feature") %>%
  dplyr::relocate(delta_mass, .after = feature)
write.csv(enal_reps, op("UCSD_enalapril_figure3_replicates.csv"), row.names = FALSE)


# ---------------- 14. Generated reporting, provenance and checks ----------------
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmtp <- function(x) ifelse(is.na(x), "NA", formatC(x, format = "e", digits = 3))
final_holm <- funnel_df[funnel_df$step == 12 & funnel_df$criterion == "joint_holm", ]
final_fc <- funnel_df[funnel_df$step == 12 & funnel_df$criterion == "fold_change_only", ]
fig3 <- enal_stats %>% dplyr::filter(abs(delta_mass + 97.0533) < 0.01)
funnel_lines <- vapply(seq_len(nrow(funnel_df)), function(i) {
  r <- funnel_df[i, ]
  cell <- function(n) ifelse(is.na(n), "", fmt(n))
  sprintf("| %s | %s | %s | %s | %s | %s | %s | %s | %s |",
    r$step, r$criterion, r$description, cell(r$n_community_level), cell(r$n_pairs),
    cell(r$n_features), cell(r$n_drugs), cell(r$n_connectivity_pairs), r$unit)
}, character(1))
fig3_lines <- if (nrow(fig3)) sprintf(
  "| %s | %s | %.3f (%.3f to %.3f) | %s | %.3f (%.3f to %.3f) | %s | %s | %s |",
  fig3$qry_id, fig3$microbial_group,
  fig3$t72_vs_t0_log2fc, fig3$t72_vs_t0_ci_low, fig3$t72_vs_t0_ci_high, fmtp(fig3$t72_vs_t0_p_up),
  fig3$group_vs_ctrl_log2fc, fig3$group_vs_ctrl_ci_low, fig3$group_vs_ctrl_ci_high, fmtp(fig3$group_vs_ctrl_p_up),
  fmtp(fig3$p_joint_holm), fig3$PASS_MICROBIAL_CANDIDATE) else
    "No enalapril-linked feature with delta approximately -97.0533 was found."

summary_lines <- c(
  "# UCSD screen full-family joint Holm analysis", "",
  paste("Generated:", started_utc),
  sprintf("R %s; limma %s.",
    getRversion(), packageVersion("limma")), "",
  "## Scope and complete testing family", "",
  sprintf("Input: %s named drugs, %s mixtures, %s features and %s culture/control samples. These results describe this experiment; they do not claim to cover other experiments in the 164-drug resource.",
    fmt(dplyr::n_distinct(incubated_drug$input_name)), fmt(length(mixes_tested)), fmt(nrow(mat)), fmt(ncol(mat))),
  sprintf("Every mixture model was fitted using ALL %s features before specificity or spectral selection. The full family comprises %s x %s x %s = %s feature-mixture-community joint hypotheses. Constant or untestable cases remain in the denominator with joint p = 1.",
    fmt(nrow(mat)), fmt(nrow(mat)), fmt(length(mixes_tested)), fmt(length(COMMUNITIES)), fmt(expected_joint_family)), "",
  "## Primary inference", "",
  sprintf("Primary components test H0 effect <= %g versus a positive effect above that boundary. The same-community joint p is max(raw temporal directional p, raw culture-versus-medium directional p). One global Holm correction covers the complete family; alpha = %g. No per-drug or per-mixture correction is substituted.", TEST_LOG2_THRESHOLD, ALPHA),
  "This is family-wise error control for the modeled joint statistical hypotheses, conditional on valid model p values. It is not a 5% FDR claim for the final candidates, and does not control spectral-annotation errors or establish microbial causality.",
  "Specificity, observed-effect, spectral, parent-tracking and potential-adduct gates are applied AFTER the global correction. Their independence from the tests is not assumed. A joint-test failure is not attributed specifically to the medium comparison: either component can limit the joint evidence.", "",
  "## Effect scale, replication and model assumptions", "",
  sprintf("The transformation is log2(peak area + %g). The offset is ADDED, not flooring or imputation. Exponentiated contrasts compare geometric means of offset areas, not raw biological fold changes. A separate descriptive detection threshold of %g is used only for replicate detection counts.", LOG_OFFSET, DETECTION_THRESHOLD),
  sprintf("There are %s culture wells per group-time condition. Different wells were sacrificed at 0 and 72 h, so samples are unpaired. Each feature's residual variance is pooled across the mixture's %s group-time cells and moderated across the full feature set using empirical Bayes. Equal residual variance across those cells remains a model assumption.", N_REP, (length(COMMUNITIES) + 1) * 2),
  sprintf("Ordinary two-sided zero-effect p values and pointwise %g%% confidence intervals are retained for transparent supplementary reporting. The primary conjunction uses the explicitly labeled one-sided component p values, not those two-sided p values. Confidence intervals are not simultaneous intervals across the screen.", CI_LEVEL * 100),
  if (TEST_LOG2_THRESHOLD == 0) sprintf("The observed %g-fold cutoff is a separate prioritization rule; the default statistical tests establish positive modeled changes, not that the true changes exceed %g-fold.", FC_CUTOFF, FC_CUTOFF) else
    sprintf("The configured statistical null boundary is %g log2 units. Report this threshold and the changed directional hypothesis explicitly.", TEST_LOG2_THRESHOLD), "",
  "## Candidate and medium-control rules", "",
  sprintf("A candidate must meet joint Holm p < %g and BOTH observed log2 effects >= log2(%g) in the SAME community. Specificity is (raw mixture mean + 1)/(raw mean across other mixtures + 1) > %g. It must also have a spectral relationship to a drug in that mixture and pass the retained parent/adduct heuristics.", ALPHA, FC_CUTOFF, SPEC_FC_CUTOFF),
  sprintf("The medium effect-size gate is culture-versus-medium log2 effect >= %g. The equivalent medium/culture ratio <= %g applies to geometric means of area + %g only; it is not a raw mean-peak-area threshold. medium_effect_disqualified and joint_statistical_failure are separate output fields.", LOG2FC_CUTOFF, 1 / FC_CUTOFF, LOG_OFFSET),
  "Parent tracking uses raw-mean (+1) temporal ratios: candidate ratio > 2 times parent ratio where a parent is identified. No identified parent means the candidate is not excluded on that rule. Correlation-group exclusion is a potential-adduct heuristic, not proof of no adduct. Supplied isotope and unknown-ion exclusion semantics are preserved.",
  "Medium-only temporal and difference-in-differences results are descriptive, unadjusted supplementary contrasts. They do not enter candidate selection. A temporal change in medium is not itself proof of abiotic chemical formation.", "",
  "## Recomputed funnel and counting units", "",
  "Pair counts before MS/MS matching mean feature-mixture pairs. After MS/MS matching they mean feature-mixture-drug-name associations. Connectivity-based associations mean feature-mixture-connectivity triples and are a separate column; different mixtures are counted separately. Shared connectivity does not merge named drugs silently.", "",
  "| Step | Criterion | Description | Cases | Pairs | Unique features | Drug names | Connectivity pairs | Unit |",
  "|---|---|---|---|---|---|---|---|---|", funnel_lines, "",
  sprintf("Final: %s unique features across %s drug names, %s named-drug associations and %s connectivity-based associations. Fold-change-only comparison: %s features across %s drug names.",
    fmt(final_holm$n_features), fmt(final_holm$n_drugs), fmt(final_holm$n_pairs), fmt(final_holm$n_connectivity_pairs),
    fmt(final_fc$n_features), fmt(final_fc$n_drugs)), "",
  "## Figure 3 desprolyl-enalapril", "",
  "These rows concern the delta approximately -97.0533 feature, not enalaprilat (delta approximately -28.03).", "",
  "| Feature | Community | Temporal log2 effect (pointwise CI) | Directional p | Culture/medium log2 effect (pointwise CI) | Directional p | Joint Holm p | Candidate |",
  "|---|---|---|---|---|---|---|---|", fig3_lines, "",
  "## Suggested statistical legend", "",
  sprintf("> Points represent %s culture wells per condition; different wells were sampled at 0 and 72 h. Limma models were fitted to log2(peak area + %g) for all features before prioritization, assuming equal residual variance across groups within each feature and empirical-Bayes moderation across features. Two one-sided positive-effect tests in the same community were combined using their maximum raw p value, followed by one Holm correction across all %s joint hypotheses. Observed offset-scale fold changes >= %g are additional prioritization criteria. Ordinary two-sided p values and pointwise %g%% confidence intervals are supplied separately.",
    N_REP, LOG_OFFSET, fmt(expected_joint_family), FC_CUTOFF, CI_LEVEL * 100), "",
  "## Output files and limits", "",
  "UCSD_joint_tests_all_features.csv.gz contains the complete preselection family and global Holm results. UCSD_screenwide_statistics.csv contains the smaller, rich specificity-passing subset. UCSD_filtered_matches_joint_holm.csv retains all specificity-passing spectral matches, including nonpassing candidates and parent-drug features. No external helper R script is required.",
  "Review UCSD_model_diagnostics.csv for model warnings. Multiplicity correction does not validate Gaussian/equal-variance assumptions or the treatment of non-detections. All claims remain limited to the stated statistical hypotheses and data scale."
)
writeLines(summary_lines, op("statistics_summary.md"))
writeLines(capture.output(sessionInfo()), op("sessionInfo.txt"))
settings <- list(started_utc = started_utc, data_dir = data_dir, output_dir = output_dir,
  alpha = ALPHA, observed_fc_cutoff = FC_CUTOFF, specificity_fc_cutoff = SPEC_FC_CUTOFF,
  log_offset = LOG_OFFSET, detection_threshold = DETECTION_THRESHOLD,
  test_log2_threshold = TEST_LOG2_THRESHOLD, ci_level = CI_LEVEL,
  n_features = nrow(mat), n_mixtures = length(mixes_tested), n_communities = length(COMMUNITIES),
  n_joint_hypotheses = expected_joint_family,
  limma_version = as.character(packageVersion("limma")), R_version = R.version.string)
dput(settings, file = op("analysis_settings.R"))
input_paths <- file.path("input", required_inputs)
write.csv(data.frame(file = required_inputs, bytes = file.info(input_paths)$size,
  md5 = unname(tools::md5sum(input_paths))), op("input_manifest.csv"), row.names = FALSE)
message("Complete. Joint Holm candidates: ", final_holm$n_features, " unique features; ",
  final_holm$n_drugs, " drug names; ", final_holm$n_pairs, " named-drug associations.\n", output_dir)
invisible(list(output_dir = output_dir, n_joint_hypotheses = expected_joint_family,
  final_counts = final_holm, fold_change_only_counts = final_fc))


}

ucsd_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (any(args %in% c("--help", "-h"))) {
    cat("Usage: Rscript UCSD_analysis_revised_2_fixed.R [--data-dir DIR] [--output-dir NEW_DIR]\n",
      "DIR must contain the input/ folder; no helper R file is needed.\n",
      "Default results: DIR/output_joint_holm/.\n",
      "In RStudio, source the script from the dataset folder, or call\n",
      "run_ucsd_analysis('/path/to/03_drug_screen').\n", sep = "")
    return(invisible(NULL))
  }
  opts <- list()
  i <- 1L
  while (i <= length(args)) {
    if (!args[i] %in% c("--data-dir", "--output-dir") || i == length(args))
      stop("Unknown or incomplete option: ", args[i], ". Use --help.")
    opts[[if (args[i] == "--data-dir") "data_dir" else "output_dir"]] <- args[i + 1L]
    i <- i + 2L
  }
  if (is.null(opts$data_dir)) {
    candidates <- unique(c(if (!is.na(UCSD_SCRIPT_FILE)) dirname(UCSD_SCRIPT_FILE), getwd(),
                           path.expand("~/Desktop/03_drug_screen")))
    found <- candidates[file.exists(file.path(candidates, "input/UCSD_updated_iimn_2_quant.csv"))]
    if (!length(found)) stop("Cannot find input/. Put the script beside input/ or use --data-dir.")
    opts$data_dir <- found[1]
  }
  do.call(run_ucsd_analysis, opts)
}
if (sys.nframe() == 0L || interactive()) ucsd_main()
