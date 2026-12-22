# =============================================================================
# microbiomeMASST hit rate for GNPS-style FASST output folders
#
# Applies the same logic as combine_masst_tsv_enveda_clean.R (Enveda) to libraries that
# were run through fasst_masst and stored as one file per query spectrum:
#
#   FASST/_<queryIndex>_<CCMSLIBxxxxxxxx>_matches.tsv
#   FASST/_<queryIndex>_<CCMSLIBxxxxxxxx>_counts_microbiome.tsv   (if any)
#
# Two match definitions are computed and compared:
#
#   Method A (primary, mirrors the Enveda script)
#     parse dataset + sample_name out of the USI in *_matches.tsv,
#     keep Delta Mass == 0, join against benchmark_file_index_471.csv (microbiomeMASST
#     file table). A spectrum is "matched" if >= 1 hit row lands in a
#     microbiomeMASST file.
#
#   Method B (pipeline's own answer)
#     the spectrum is "matched" if its *_counts_microbiome.tsv exists
#     and contains >= 1 data row.
#
# Reported at two levels:
#   spectrum level  = unique GNPS library accession (CCMSLIB...)
#   structure level = unique InChIKey (fetched from GNPS, cached on disk)
#
# =============================================================================

library(data.table)

# =============================================================================
# CONFIG  -- edit this block only
# =============================================================================

file_info_path <- "inputs/benchmark_file_index_471.csv"

# dir       = folder that CONTAINS the *_matches.tsv files
# gnps_name = GNPS library name, used to pull structure metadata AND to check
#             how many library entries were actually queried.
#             (verified from library accessions)
libraries <- list(
  nacyl_lipids = list(
    dir       = "inputs/nacyl_lipids/FASST",
    gnps_name = "GNPS-N-ACYL-LIPIDS-MASSQL"
  ),
  bilelib19 = list(
    dir       = "inputs/bilelib19/FASST",
    gnps_name = "BILELIB19"
  ),
  carnitine_synthetic = list(
    dir       = "inputs/carnitine_synthetic/FASST",
    gnps_name = "GNPS-SYNTHESIS-CARNITINES"
  )
)

out_dir <- "results/masst_hit_rate_summary"

# Delta mass tolerance. 0 = exact, identical to the Enveda script.
delta_mass_tol <- 0

# Fetch structure metadata (InChIKey) from GNPS for structure-level numbers.
fetch_structures <- TRUE

# Write the per-library combined + annotated hit tables (can be large).
write_combined_tables <- TRUE

chunk_size <- 500

# Use microbiomeMASST_hit_rate_standardized.R for an independent Enveda calculation.
enveda_reference <- NULL

# =============================================================================
# SETUP
# =============================================================================

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cache_dir <- file.path(out_dir, "gnps_metadata_cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

if (fetch_structures && !requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package 'jsonlite' is required when fetch_structures = TRUE.")
}


# =============================================================================
# 1. LOAD microbiomeMASST FILE TABLE  (once, shared by all libraries)
# =============================================================================

cat("Loading microbiomeMASST file table...\n")

file_info <- fread(file_info_path, colClasses = "character")

if (!"Filepath" %in% names(file_info)) {
  stop("Column 'Filepath' is missing from benchmark_file_index_471.csv.")
}

if ("MassIVE" %in% names(file_info)) {
  setnames(file_info, "MassIVE", "dataset")
}

if (!"dataset" %in% names(file_info)) {
  stop("No 'dataset' or 'MassIVE' column found in benchmark_file_index_471.csv.")
}

# Same key construction as the Enveda script: dataset + basename without
# extension. This absorbs ccms_peak/peak and .mzML/.mzXML differences.
file_info[
  ,
  sample_name := sub(
    "\\.mz[X]?ML$",
    "",
    basename(Filepath),
    ignore.case = TRUE
  )
]

file_info_keys <- unique(file_info[, .(dataset, sample_name)])
file_info_keys[, matched := TRUE]

cat(
  "microbiomeMASST files:", nrow(file_info),
  "| unique dataset+sample keys:", nrow(file_info_keys),
  "| datasets:", uniqueN(file_info$dataset), "\n\n"
)


# =============================================================================
# 2. HELPERS
# =============================================================================

# --- USI -> dataset / sample_name ------------------------------------------
# USI format: mzspec:MSV000083297:ccms_peak/RawData/Foo.mzML:scan:1688
parse_usi <- function(dt) {
  dt[, dataset := sub("^mzspec:([^:]+):.*$", "\\1", USI)]
  dt[, usi_path := sub("^mzspec:[^:]+:(.*):scan:[^:]*$", "\\1", USI)]
  dt[
    ,
    sample_name := sub(
      "\\.mz[X]?ML$",
      "",
      basename(usi_path),
      ignore.case = TRUE
    )
  ]
  dt[]
}

# --- cheap row count (header excluded), no full parse ------------------------
count_data_rows <- function(path) {
  if (!file.exists(path)) return(0L)
  if (file.size(path) < 10) return(0L)
  n <- tryCatch(
    length(readLines(path, warn = FALSE)),
    error = function(e) 0L
  )
  max(0L, n - 1L)
}

# --- whole GNPS library metadata, cached on disk -----------------------------
#
# IMPORTANT: use the library-level JSON, not the per-spectrum endpoint.
# Verified against all three libraries: the per-spectrum endpoint
# (gnpsspectrum?SpectrumID=...) does NOT return InChIKey, and for
# GNPS-N-ACYL-LIPIDS-MASSQL and GNPS-SYNTHESIS-CARNITINES it returns
# INCHI = "N/A" as well, so structure-level counts would silently degrade to
# SMILES-string matching. The library JSON carries InChIKey_smiles.
#
gnps_library_table <- function(gnps_name) {

  if (is.null(gnps_name) || is.na(gnps_name) || gnps_name == "") return(NULL)

  cache_file <- file.path(cache_dir, paste0(gnps_name, "_library.rds"))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  json_file <- file.path(cache_dir, paste0(gnps_name, ".json"))
  url <- paste0("https://external.gnps2.org/gnpslibrary/", gnps_name, ".json")

  if (!file.exists(json_file)) {
    cat("Downloading GNPS library JSON:", url, "\n")
    ok <- tryCatch(
      {
        utils::download.file(url, json_file, mode = "wb", quiet = FALSE)
        TRUE
      },
      error = function(e) {
        warning("Download failed for ", gnps_name, ": ", conditionMessage(e))
        FALSE
      }
    )
    if (!ok) return(NULL)
  }

  cat("Parsing", gnps_name, "JSON...\n")

  raw <- tryCatch(
    jsonlite::fromJSON(json_file, simplifyDataFrame = TRUE, flatten = TRUE),
    error = function(e) {
      warning("Could not parse ", gnps_name, " JSON: ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(raw) || length(raw) == 0) return(NULL)

  dt <- as.data.table(raw)

  pick <- function(nm) if (nm %in% names(dt)) as.character(dt[[nm]]) else NA_character_

  out <- data.table(
    accession      = pick("spectrum_id"),
    CompoundName   = pick("Compound_Name"),
    Smiles         = pick("Smiles"),
    INCHI          = pick("INCHI"),
    InChIKey       = pick("InChIKey_smiles"),
    InChIKey_inchi = pick("InChIKey_inchi"),
    Formula        = pick("Formula_smiles"),
    Adduct         = pick("Adduct"),
    IonMode        = pick("Ion_Mode"),
    LibraryClass   = pick("Library_Class")
  )

  na_ish <- function(x) is.na(x) | x == "" | x == "N/A"

  out[
    ,
    structure_key := fifelse(
      !na_ish(InChIKey), InChIKey,
      fifelse(
        !na_ish(InChIKey_inchi), InChIKey_inchi,
        fifelse(
          !na_ish(INCHI), paste0("INCHI:", INCHI),
          fifelse(!na_ish(Smiles), paste0("SMILES:", Smiles), NA_character_)
        )
      )
    )
  ]

  out <- unique(out, by = "accession")

  saveRDS(out, cache_file)
  out
}

# --- fallback: GNPS metadata for one accession, cached on disk ---------------
gnps_spectrum_meta <- function(accession) {

  cache_file <- file.path(cache_dir, paste0(accession, ".rds"))

  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }

  url <- paste0(
    "https://external.gnps2.org/gnpsspectrum?SpectrumID=",
    accession
  )

  res <- tryCatch(
    jsonlite::fromJSON(url, simplifyVector = FALSE),
    error = function(e) NULL
  )

  ann <- if (!is.null(res) && length(res$annotations) > 0) {
    res$annotations[[1]]
  } else {
    list()
  }

  get1 <- function(x, key) {
    v <- x[[key]]
    if (is.null(v) || length(v) == 0) NA_character_ else as.character(v)[1]
  }

  out <- data.table(
    accession         = accession,
    CompoundName      = get1(ann, "Compound_Name"),
    Smiles            = get1(ann, "Smiles"),
    INCHI             = get1(ann, "INCHI"),
    InChIKey          = get1(ann, "InChIKey_smiles"),
    Adduct            = get1(ann, "Adduct"),
    IonMode           = get1(ann, "Ion_Mode"),
    library_membership = if (!is.null(res$spectruminfo)) {
      get1(res$spectruminfo, "library_membership")
    } else {
      NA_character_
    }
  )

  # The public spectrum endpoint does not always expose InChIKey. Fall back to
  # a deterministic structure key so structure-level counts still work.
  out[
    ,
    structure_key := fifelse(
      !is.na(InChIKey) & InChIKey != "" & InChIKey != "N/A",
      InChIKey,
      fifelse(
        !is.na(INCHI) & INCHI != "" & INCHI != "N/A",
        paste0("INCHI:", INCHI),
        fifelse(
          !is.na(Smiles) & Smiles != "" & Smiles != "N/A",
          paste0("SMILES:", Smiles),
          NA_character_
        )
      )
    )
  ]

  saveRDS(out, cache_file)
  Sys.sleep(0.05)

  out
}

fetch_accession_metadata <- function(accessions) {

  cat("Fetching GNPS metadata for", length(accessions), "accessions",
      "one by one (cached in", cache_dir, ")\n")

  res <- vector("list", length(accessions))

  for (i in seq_along(accessions)) {
    res[[i]] <- gnps_spectrum_meta(accessions[i])
    if (i %% 250 == 0) {
      cat("  ", i, "/", length(accessions), "\n")
    }
  }

  rbindlist(res, use.names = TRUE, fill = TRUE)
}


# =============================================================================
# 3. MAIN PER-LIBRARY ROUTINE
# =============================================================================

process_library <- function(lib_name, fasst_dir, gnps_name = NA_character_) {

  cat("============================================================\n")
  cat("LIBRARY:", lib_name, "\n")
  cat("dir:", fasst_dir, "\n")
  cat("GNPS library:", gnps_name, "\n")
  cat("============================================================\n")

  if (!dir.exists(fasst_dir)) {
    warning("Directory not found, skipping: ", fasst_dir)
    return(NULL)
  }

  # -------------------------------------------------------------------------
  # 3.1 Enumerate query spectra (denominator = files that were actually run)
  # -------------------------------------------------------------------------

  match_paths <- list.files(
    fasst_dir,
    pattern = "_matches\\.tsv$",
    full.names = TRUE
  )

  if (length(match_paths) == 0) {
    warning("No *_matches.tsv found in ", fasst_dir)
    return(NULL)
  }

  accessions <- sub(
    "^.*_(CCMSLIB[0-9]+)_matches\\.tsv$",
    "\\1",
    basename(match_paths)
  )

  bad <- !grepl("^CCMSLIB[0-9]+$", accessions)
  if (any(bad)) {
    warning(
      sum(bad), " file(s) in ", lib_name,
      " do not follow _<idx>_<CCMSLIB...>_matches.tsv and were dropped."
    )
    match_paths <- match_paths[!bad]
    accessions  <- accessions[!bad]
  }

  queries <- data.table(
    path      = match_paths,
    accession = accessions,
    prefix    = sub("_matches\\.tsv$", "", match_paths)
  )

  dup_acc <- queries[, .N, by = accession][N > 1]

  cat("Query files (*_matches.tsv):", nrow(queries), "\n")
  cat("Unique library accessions   :", uniqueN(queries$accession), "\n")
  if (nrow(dup_acc) > 0) {
    cat("NOTE:", nrow(dup_acc),
        "accession(s) appear in more than one query file",
        "(counted once at spectrum level).\n")
  }

  # -------------------------------------------------------------------------
  # 3.2 / 3.3  Method A
  #
  # Read *_matches.tsv in chunks and reduce inside the loop:
  # delta-mass filter -> USI parse -> join to microbiomeMASST file keys ->
  # keep only the matched rows. Only matched rows are held in memory, so this
  # scales to libraries with very large hit tables (e.g. bile acids).
  # -------------------------------------------------------------------------

  chunks <- split(
    seq_len(nrow(queries)),
    ceiling(seq_len(nrow(queries)) / chunk_size)
  )

  n_empty        <- 0L
  n_all_rows     <- 0L
  n_dm_rows      <- 0L
  datasets_seen  <- character(0)
  matched_list   <- list()

  info_datasets <- unique(file_info$dataset)

  for (i in seq_along(chunks)) {

    idx <- chunks[[i]]

    dt_list <- lapply(idx, function(j) {

      dt <- tryCatch(
        fread(queries$path[j], colClasses = "character", showProgress = FALSE),
        error = function(e) NULL
      )

      if (is.null(dt) || nrow(dt) == 0) return(NULL)

      dt[, accession := queries$accession[j]]
      dt
    })

    n_empty <- n_empty + sum(vapply(dt_list, is.null, logical(1)))

    dt_list <- Filter(Negate(is.null), dt_list)
    if (length(dt_list) == 0) {
      cat(sprintf("  chunk %d/%d (all empty)\n", i, length(chunks)))
      next
    }

    batch <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)
    rm(dt_list)

    if (!"USI" %in% names(batch)) {
      stop("Column 'USI' missing from matches files in ", lib_name)
    }

    dm_col <- grep("^delta[ _]?mass$", names(batch), ignore.case = TRUE,
                   value = TRUE)
    if (length(dm_col) != 1) {
      stop("Could not identify a unique Delta Mass column in ", lib_name)
    }

    n_all_rows <- n_all_rows + nrow(batch)

    batch[, delta_mass_num := as.numeric(get(dm_col))]
    batch <- batch[
      !is.na(delta_mass_num) & abs(delta_mass_num) <= delta_mass_tol
    ]

    if (nrow(batch) == 0) {
      cat(sprintf("  chunk %d/%d\n", i, length(chunks)))
      next
    }

    n_dm_rows <- n_dm_rows + nrow(batch)

    batch <- parse_usi(batch)
    datasets_seen <- union(datasets_seen, unique(batch$dataset))

    batch <- file_info_keys[batch, on = .(dataset, sample_name)]
    batch[is.na(matched), matched := FALSE]

    keep <- batch[
      matched == TRUE,
      .(accession, dataset, sample_name, USI, delta_mass_num)
    ]

    if (nrow(keep) > 0) matched_list[[length(matched_list) + 1L]] <- keep

    rm(batch, keep); gc()

    cat(sprintf("  chunk %d/%d\n", i, length(chunks)))
  }

  cat("Query files with zero MASST hits:", n_empty, "\n")

  matched_rows <- if (length(matched_list) > 0) {
    rbindlist(matched_list, use.names = TRUE, fill = TRUE)
  } else {
    data.table(
      accession = character(0), dataset = character(0),
      sample_name = character(0), USI = character(0),
      delta_mass_num = numeric(0)
    )
  }
  rm(matched_list); gc()

  acc_matched_A <- unique(matched_rows$accession)

  cat("\n-- Method A (USI x file_info) --\n")
  cat("MASST hit rows total          :", n_all_rows, "\n")
  cat("Rows kept after delta-mass    :", n_dm_rows, "\n")
  cat("Rows in microbiomeMASST files :", nrow(matched_rows), "\n")
  cat("Datasets in hits present in microbiomeMASST:",
      sum(datasets_seen %in% info_datasets),
      "of", length(datasets_seen), "\n")

  # -------------------------------------------------------------------------
  # 3.4 Method B: existing *_counts_microbiome.tsv
  # -------------------------------------------------------------------------

  cm_paths <- paste0(queries$prefix, "_counts_microbiome.tsv")
  cm_rows  <- vapply(cm_paths, count_data_rows, integer(1))

  queries[, counts_microbiome_rows := cm_rows]

  acc_matched_B <- unique(queries[counts_microbiome_rows > 0, accession])

  cat("\n-- Method B (_counts_microbiome.tsv) --\n")
  cat("Query files with a non-empty counts_microbiome:",
      sum(cm_rows > 0), "\n")

  # -------------------------------------------------------------------------
  # 3.5 Spectrum-level numbers
  # -------------------------------------------------------------------------

  acc_all <- unique(queries$accession)

  n_total    <- length(acc_all)
  n_match_A  <- length(intersect(acc_matched_A, acc_all))
  n_match_B  <- length(intersect(acc_matched_B, acc_all))

  agree_both <- length(intersect(acc_matched_A, acc_matched_B))
  only_A     <- setdiff(acc_matched_A, acc_matched_B)
  only_B     <- setdiff(acc_matched_B, acc_matched_A)

  cat("\n-- Spectrum level (unique library accessions) --\n")
  cat("Queried             :", n_total, "\n")
  cat("Matched (Method A)  :", n_match_A,
      sprintf("(%.2f%%)", 100 * n_match_A / n_total), "\n")
  cat("Matched (Method B)  :", n_match_B,
      sprintf("(%.2f%%)", 100 * n_match_B / n_total), "\n")
  cat("Agreement           :", agree_both,
      "| A only:", length(only_A),
      "| B only:", length(only_B), "\n")

  # -------------------------------------------------------------------------
  # 3.6 Structure-level numbers
  # -------------------------------------------------------------------------

  meta <- NULL
  n_struct_total <- NA_integer_
  n_struct_A     <- NA_integer_
  n_struct_B     <- NA_integer_
  n_lib_total    <- NA_integer_
  n_not_queried  <- NA_integer_

  if (fetch_structures) {

    lib_tbl <- gnps_library_table(gnps_name)

    if (!is.null(lib_tbl) && nrow(lib_tbl) > 0) {

      # ---- coverage: did every library entry actually get queried? ----------
      n_lib_total   <- nrow(lib_tbl)
      not_queried   <- setdiff(lib_tbl$accession, acc_all)
      n_not_queried <- length(not_queried)
      extra_queried <- setdiff(acc_all, lib_tbl$accession)

      cat("\n-- Library coverage --\n")
      cat("Spectra in", gnps_name, ":", n_lib_total, "\n")
      cat("Queried                     :", length(acc_all), "\n")
      cat("In library but NOT queried  :", n_not_queried, "\n")
      cat("Queried but not in library  :", length(extra_queried), "\n")

      if (n_not_queried > 0) {
        fwrite(
          lib_tbl[accession %in% not_queried,
                  .(accession, CompoundName, Smiles, InChIKey)],
          file.path(out_dir, paste0(lib_name, "_not_queried.tsv")),
          sep = "\t"
        )
      }

      meta <- lib_tbl[accession %in% acc_all]

      missing_meta <- setdiff(acc_all, lib_tbl$accession)
      if (length(missing_meta) > 0) {
        meta <- rbindlist(
          list(meta, fetch_accession_metadata(missing_meta)),
          use.names = TRUE, fill = TRUE
        )
      }

    } else {
      warning(
        "No library JSON for ", lib_name,
        "; falling back to the per-spectrum endpoint. ",
        "That endpoint does not return InChIKey, so structure-level ",
        "counts will be SMILES/InChI-string based."
      )
      meta <- fetch_accession_metadata(acc_all)
    }

    n_no_struct <- meta[is.na(structure_key), .N]
    n_true_ik   <- meta[
      !is.na(InChIKey) & InChIKey != "" & InChIKey != "N/A", .N
    ]

    cat("\n-- Structure metadata --\n")
    cat("Accessions with any structure:", nrow(meta) - n_no_struct,
        "of", nrow(meta), "\n")
    cat("Accessions with a real InChIKey from GNPS:", n_true_ik, "\n")
    if (n_true_ik < nrow(meta) - n_no_struct) {
      cat("NOTE: some structure keys fall back to InChI/SMILES strings;",
          "these are exact-string keys, not InChIKey-normalised.\n")
    }

    meta_ok <- meta[!is.na(structure_key)]

    n_struct_total <- uniqueN(meta_ok$structure_key)
    n_struct_A <- uniqueN(
      meta_ok[accession %in% acc_matched_A, structure_key]
    )
    n_struct_B <- uniqueN(
      meta_ok[accession %in% acc_matched_B, structure_key]
    )

    cat("\n-- Structure level (unique structures) --\n")
    cat("Queried             :", n_struct_total, "\n")
    cat("Matched (Method A)  :", n_struct_A,
        sprintf("(%.2f%%)", 100 * n_struct_A / n_struct_total), "\n")
    cat("Matched (Method B)  :", n_struct_B,
        sprintf("(%.2f%%)", 100 * n_struct_B / n_struct_total), "\n")

    # matched structure list
    matched_structures <- unique(
      meta_ok[
        accession %in% acc_matched_A,
        .(structure_key, InChIKey, CompoundName, Smiles, accession)
      ],
      by = "structure_key"
    )
    setorder(matched_structures, CompoundName, na.last = TRUE)

    fwrite(
      matched_structures,
      file.path(out_dir, paste0(lib_name, "_matched_structures.tsv")),
      sep = "\t"
    )
  }

  # -------------------------------------------------------------------------
  # 3.7 Per-accession detail + optional annotated hit table
  # -------------------------------------------------------------------------

  per_acc <- queries[
    ,
    .(
      n_query_files = .N,
      counts_microbiome_rows = sum(counts_microbiome_rows)
    ),
    by = accession
  ]

  hits_by_acc <- matched_rows[
    ,
    .(
      n_microbiome_hit_rows = .N,
      n_microbiome_files = uniqueN(paste(dataset, sample_name, sep = "|||")),
      n_datasets = uniqueN(dataset)
    ),
    by = accession
  ]

  per_acc <- merge(per_acc, hits_by_acc, by = "accession", all.x = TRUE)
  per_acc[is.na(n_microbiome_hit_rows), n_microbiome_hit_rows := 0L]
  per_acc[is.na(n_microbiome_files), n_microbiome_files := 0L]
  per_acc[is.na(n_datasets), n_datasets := 0L]

  per_acc[, matched_A := accession %in% acc_matched_A]
  per_acc[, matched_B := accession %in% acc_matched_B]
  per_acc[, methods_agree := matched_A == matched_B]

  if (!is.null(meta)) {
    per_acc <- merge(
      per_acc,
      meta[, .(accession, CompoundName, InChIKey, structure_key)],
      by = "accession",
      all.x = TRUE
    )
  }

  setorder(per_acc, -n_datasets, -n_microbiome_files)

  fwrite(
    per_acc,
    file.path(out_dir, paste0(lib_name, "_per_accession.tsv")),
    sep = "\t"
  )

  if (write_combined_tables) {
    fwrite(
      matched_rows,
      file.path(out_dir, paste0(lib_name, "_microbiomeMASST_hits.tsv")),
      sep = "\t"
    )
  }

  cat("\n")

  list(
    summary = data.table(
      library                 = lib_name,
      gnps_library            = gnps_name,
      library_spectra_total   = n_lib_total,
      library_not_queried     = n_not_queried,
      query_files             = nrow(queries),
      queries_with_zero_hits  = n_empty,
      masst_hit_rows          = n_all_rows,
      rows_after_delta_mass   = n_dm_rows,
      rows_in_microbiomemasst = nrow(matched_rows),

      spectra_queried         = n_total,
      spectra_matched_A       = n_match_A,
      pct_spectra_A           = round(100 * n_match_A / n_total, 2),
      spectra_matched_B       = n_match_B,
      pct_spectra_B           = round(100 * n_match_B / n_total, 2),
      spectra_A_only          = length(only_A),
      spectra_B_only          = length(only_B),

      structures_queried      = n_struct_total,
      structures_matched_A    = n_struct_A,
      pct_structures_A        = round(100 * n_struct_A / n_struct_total, 2),
      structures_matched_B    = n_struct_B,
      pct_structures_B        = round(100 * n_struct_B / n_struct_total, 2)
    ),
    per_accession = per_acc
  )
}


# =============================================================================
# 4. RUN
# =============================================================================

results <- list()

for (nm in names(libraries)) {
  results[[nm]] <- tryCatch(
    process_library(
      nm,
      libraries[[nm]]$dir,
      libraries[[nm]]$gnps_name
    ),
    error = function(e) {
      warning("FAILED for ", nm, ": ", conditionMessage(e))
      NULL
    }
  )
}

results <- Filter(Negate(is.null), results)

summary_all <- rbindlist(
  lapply(results, `[[`, "summary"),
  use.names = TRUE,
  fill = TRUE
)

# Append Enveda reference row for a like-for-like table
if (!is.null(enveda_reference)) {
  summary_all <- rbindlist(
    list(
      summary_all,
      data.table(
        library              = "enveda (reference)",
        spectra_queried      = enveda_reference$n_spectra_total,
        spectra_matched_A    = enveda_reference$n_spectra_matched,
        pct_spectra_A        = round(
          100 * enveda_reference$n_spectra_matched /
            enveda_reference$n_spectra_total, 2
        ),
        structures_queried   = enveda_reference$n_structures_total,
        structures_matched_A = enveda_reference$n_structures_matched,
        pct_structures_A     = round(
          100 * enveda_reference$n_structures_matched /
            enveda_reference$n_structures_total, 2
        )
      )
    ),
    use.names = TRUE,
    fill = TRUE
  )
}

fwrite(
  summary_all,
  file.path(out_dir, "microbiomeMASST_hit_rate_summary.tsv"),
  sep = "\t"
)

cat("\n\n")
cat("============================================================\n")
cat("FINAL SUMMARY  (A = USI x file_info, B = counts_microbiome)\n")
cat("============================================================\n")

print(
  summary_all[
    ,
    .(
      library,
      library_spectra_total, library_not_queried,
      spectra_queried,
      spectra_matched_A, pct_spectra_A,
      spectra_matched_B, pct_spectra_B,
      structures_queried,
      structures_matched_A, pct_structures_A
    )
  ]
)

cat("\nWritten to:", out_dir, "\n")
