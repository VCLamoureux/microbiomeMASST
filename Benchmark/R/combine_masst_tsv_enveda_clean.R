# =============================================================================
# Enveda -> microbiomeMASST hit rate
#
# Numbered TSV files represent individual queries. The analysis processes
# them in chunks and joins metadata to unique matched feature IDs.
# The first chunk defines the output columns. Empty and unreadable files
# are counted separately.
#
# Definitions
#   query set   = numbered TSVs in masst_dir (1.tsv, 2.tsv, ...)
#   a hit row   = delta_mass == 0 AND dataset+sample_name present in file_info
#   spectrum    = SCANS / feature_id
#   structure   = INCHIKEY (non-empty)
#   denominator = spectra / structures among ACTUALLY QUERIED spectra
#
# =============================================================================

library(data.table)

# =============================================================================
# CONFIG
# =============================================================================

masst_dir      <- "inputs/masst_result"
file_info_path <- "inputs/benchmark_file_index_471.csv"
metadata_path  <- "inputs/ms2db_df.tsv"

out_dir <- "results/enveda"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

chunk_size <- 500

# Require a reported precursor delta mass of zero.
DELTA_TOL <- 0

# Write one row per matched hit (feature_id x microbiomeMASST file).
write_matched_hits <- TRUE


# =============================================================================
# 1. FIND QUERY FILES  (denominator)
# =============================================================================

tsv_paths <- list.files(
  masst_dir,
  pattern = "^[0-9]+\\.tsv$",
  full.names = TRUE
)

if (length(tsv_paths) == 0) {
  stop("No numbered query TSVs found in ", masst_dir)
}

feature_ids <- as.integer(tools::file_path_sans_ext(basename(tsv_paths)))

if (anyNA(feature_ids)) {
  stop("Some MASST filenames could not be converted to integer feature IDs.")
}

if (anyDuplicated(feature_ids)) {
  stop("Duplicate feature IDs detected among MASST result files.")
}

cat("--- Query files ---\n")
cat("MASST query files:", length(tsv_paths), "\n")
cat("Feature ID range :", range(feature_ids), "\n\n")


# =============================================================================
# 2. microbiomeMASST FILE TABLE
# =============================================================================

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

file_info[
  ,
  sample_name := sub("\\.mz[X]?ML$", "", basename(Filepath), ignore.case = TRUE)
]

dup_keys <- file_info[, .N, by = .(dataset, sample_name)][N > 1]

cat("--- microbiomeMASST file table ---\n")
cat("Files                     :", nrow(file_info), "\n")
cat("Unique dataset+sample keys:", uniqueN(file_info[, .(dataset, sample_name)]), "\n")
cat("Duplicated keys           :", nrow(dup_keys), "\n")

if (nrow(dup_keys) > 0) {
  warning(
    nrow(dup_keys), " dataset+sample_name combinations are duplicated in ",
    "file_info. They are de-duplicated before joining, so hit rows are not ",
    "inflated, but inspect them before interpreting file-level counts."
  )
}

file_info_keys <- unique(file_info[, .(dataset, sample_name)])
file_info_keys[, matched := TRUE]

info_datasets <- unique(file_info$dataset)

cat("\n")


# =============================================================================
# 3. READ QUERY FILES IN CHUNKS AND REDUCE
# =============================================================================

matched_path <- file.path(out_dir, "masst_matched_hits.tsv")
if (write_matched_hits && file.exists(matched_path)) file.remove(matched_path)

chunks <- split(
  seq_along(tsv_paths),
  ceiling(seq_along(tsv_paths) / chunk_size)
)

n_empty       <- 0L
n_unreadable  <- 0L
n_hit_rows    <- 0
n_dm_rows     <- 0
n_matched_rows <- 0

matched_ids   <- integer(0)
datasets_seen <- character(0)
hit_ids       <- integer(0)

matched_cols  <- NULL   # pinned by the first written chunk

for (i in seq_along(chunks)) {

  idx <- chunks[[i]]

  dt_list <- lapply(idx, function(j) {

    dt <- tryCatch(
      fread(tsv_paths[j], colClasses = "character", showProgress = FALSE),
      error = function(e) {
        message("Could not read: ", basename(tsv_paths[j]), " | ",
                conditionMessage(e))
        "ERROR"
      }
    )

    if (identical(dt, "ERROR")) return("ERROR")
    if (is.null(dt) || nrow(dt) == 0) return(NULL)

    dt[, feature_id := feature_ids[j]]
    dt
  })

  n_unreadable <- n_unreadable + sum(vapply(dt_list, identical, logical(1), "ERROR"))
  dt_list <- dt_list[!vapply(dt_list, identical, logical(1), "ERROR")]

  n_empty <- n_empty + sum(vapply(dt_list, is.null, logical(1)))
  dt_list <- Filter(Negate(is.null), dt_list)

  if (length(dt_list) == 0) {
    cat(sprintf("chunk %d/%d (%d files, all empty)\n",
                i, length(chunks), length(idx)))
    next
  }

  batch <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)
  rm(dt_list)

  for (req in c("delta_mass", "dataset", "file")) {
    if (!req %in% names(batch)) {
      stop("Column '", req, "' is missing from the MASST results (chunk ", i, ").")
    }
  }

  n_hit_rows <- n_hit_rows + nrow(batch)
  hit_ids    <- union(hit_ids, unique(batch$feature_id))

  # --- delta mass -----------------------------------------------------------
  batch[, delta_mass_num := as.numeric(delta_mass)]
  batch <- batch[!is.na(delta_mass_num) & abs(delta_mass_num) <= DELTA_TOL]

  if (nrow(batch) == 0) {
    cat(sprintf("chunk %d/%d (%d files)\n", i, length(chunks), length(idx)))
    next
  }

  n_dm_rows <- n_dm_rows + nrow(batch)

  # --- key + join -----------------------------------------------------------
  batch[
    ,
    sample_name := sub("\\.mz[X]?ML$", "", basename(file), ignore.case = TRUE)
  ]

  datasets_seen <- union(datasets_seen, unique(batch$dataset))

  batch <- file_info_keys[batch, on = .(dataset, sample_name)]
  batch[is.na(matched), matched := FALSE]

  keep_cols <- c(
    intersect(c("feature_id", "dataset", "sample_name", "scan", "cosine"),
              names(batch)),
    "delta_mass_num"
  )

  keep <- batch[matched == TRUE, ..keep_cols]

  if (nrow(keep) > 0) {

    n_matched_rows <- n_matched_rows + nrow(keep)
    matched_ids    <- union(matched_ids, unique(keep$feature_id))

    if (write_matched_hits) {

      if (is.null(matched_cols)) {
        matched_cols <- names(keep)
        fwrite(keep, matched_path, sep = "\t")
      } else {
        # pin the column set so appended rows can never shift
        if (!identical(sort(names(keep)), sort(matched_cols))) {
          stop(
            "Chunk ", i, " has a different column set than the first chunk (",
            paste(setdiff(names(keep), matched_cols), collapse = ", "),
            " extra / ",
            paste(setdiff(matched_cols, names(keep)), collapse = ", "),
            " missing). Appending would misalign the output."
          )
        }
        setcolorder(keep, matched_cols)
        fwrite(keep, matched_path, sep = "\t", append = TRUE)
      }
    }
  }

  rm(batch, keep); gc()

  cat(sprintf("chunk %d/%d (%d files)\n", i, length(chunks), length(idx)))
}

cat("\n--- MASST summary ---\n")
cat("Total hit rows                    :", n_hit_rows, "\n")
cat("Queries with >=1 hit              :", length(hit_ids), "\n")
cat("Queries with no hit               :", length(feature_ids) - length(hit_ids), "\n")
cat("Query files empty                 :", n_empty, "\n")
cat("Query files unreadable            :", n_unreadable, "\n")
cat("Hit rows with delta_mass in range :", n_dm_rows, "\n")
cat("Hit rows in microbiomeMASST files :", n_matched_rows, "\n")
cat("Datasets seen in hits             :", length(datasets_seen), "\n")
cat("  of which in microbiomeMASST     :", sum(datasets_seen %in% info_datasets), "\n")

if (n_unreadable > 0) {
  warning(n_unreadable, " query file(s) could not be read. ",
          "They are counted in the denominator but contribute no hits, ",
          "which biases the hit rate DOWN. Re-run those queries.")
}

cat("\n")


# =============================================================================
# 4. ENVEDA METADATA
# =============================================================================

metadata <- fread(metadata_path)

if (!"SCANS" %in% names(metadata)) {
  stop("Column 'SCANS' is missing from ms2db_df.tsv.")
}

metadata[, SCANS := as.integer(SCANS)]

if (anyDuplicated(metadata$SCANS)) {
  stop("SCANS is not unique in the Enveda metadata.")
}

setnames(metadata, "SCANS", "feature_id")

missing_queries   <- setdiff(metadata$feature_id, feature_ids)
unknown_query_ids <- setdiff(feature_ids, metadata$feature_id)

cat("--- Query coverage ---\n")
cat("Enveda spectra in metadata          :", nrow(metadata), "\n")
cat("MASST query files                   :", length(feature_ids), "\n")
cat("Metadata spectra with no query TSV  :", length(missing_queries), "\n")
cat("Query IDs absent from metadata      :", length(unknown_query_ids), "\n")

if (length(unknown_query_ids) > 0) {
  warning(
    length(unknown_query_ids), " queried spectra have no metadata row. ",
    "They are excluded from both numerator and denominator."
  )
}

metadata_queried <- metadata[feature_id %in% feature_ids]

cat("Metadata rows actually queried      :", nrow(metadata_queried), "\n\n")


# =============================================================================
# 5. SPECTRUM AND STRUCTURE LEVEL
# =============================================================================

# Numerator restricted to spectra that have metadata.
matched_meta <- metadata[feature_id %in% matched_ids]

n_spectra_total   <- nrow(metadata_queried)
n_spectra_matched <- nrow(matched_meta)

has_ik <- function(dt) dt[!is.na(INCHIKEY) & INCHIKEY != ""]

n_structures_total   <- uniqueN(has_ik(metadata_queried)$INCHIKEY)
n_structures_matched <- uniqueN(has_ik(matched_meta)$INCHIKEY)

pct_spectra    <- 100 * n_spectra_matched / n_spectra_total
pct_structures <- 100 * n_structures_matched / n_structures_total

n_matched_no_meta <- length(setdiff(matched_ids, metadata$feature_id))
if (n_matched_no_meta > 0) {
  warning(n_matched_no_meta, " matched spectra had no metadata row and are ",
          "excluded from the numerator.")
}

cat("============================================================\n")
cat("FINAL ENVEDA -> microbiomeMASST RESULTS\n")
cat("============================================================\n")
cat("Enveda spectra actually queried:", n_spectra_total, "\n")
cat("Enveda spectra with >=1 microbiomeMASST match:", n_spectra_matched, "\n")
cat("Percent of queried spectra matching microbiomeMASST:",
    round(pct_spectra, 2), "%\n\n")
cat("Unique Enveda structures actually queried:", n_structures_total, "\n")
cat("Unique Enveda structures with >=1 microbiomeMASST match:",
    n_structures_matched, "\n")
cat("Percent of queried structures matching microbiomeMASST:",
    round(pct_structures, 2), "%\n")
cat("============================================================\n\n")


# =============================================================================
# 6. OUTPUT TABLES
# =============================================================================

meta_cols <- intersect(
  c("feature_id", "INCHIKEY", "TITLE", "MOLECULAR_FORMULA", "SMILES",
    "PUBCHEM_CID"),
  names(metadata)
)

matched_structures <- unique(
  has_ik(matched_meta)[, ..meta_cols],
  by = "INCHIKEY"
)

if ("TITLE" %in% names(matched_structures)) {
  setorderv(matched_structures, "TITLE", na.last = TRUE)
}

fwrite(
  matched_structures,
  file.path(out_dir, "Enveda_structures_matching_microbiomeMASST.tsv"),
  sep = "\t"
)

# Structure-level detail, rebuilt from the matched hit rows on disk.
if (write_matched_hits && file.exists(matched_path)) {

  hits <- fread(matched_path)

  hits <- metadata[, .(feature_id, INCHIKEY)][hits, on = "feature_id"]
  hits <- hits[!is.na(INCHIKEY) & INCHIKEY != ""]

  structure_summary <- hits[
    ,
    .(
      n_query_spectra   = uniqueN(feature_id),
      n_masst_hits      = .N,
      n_matching_files  = uniqueN(paste(dataset, sample_name, sep = "|||")),
      n_datasets        = uniqueN(dataset)
    ),
    by = INCHIKEY
  ]

  structure_summary <- merge(
    structure_summary,
    unique(has_ik(metadata)[, ..meta_cols], by = "INCHIKEY")[
      , setdiff(meta_cols, "feature_id"), with = FALSE
    ],
    by = "INCHIKEY",
    all.x = TRUE
  )

  setorder(structure_summary, -n_datasets, -n_matching_files)

  fwrite(
    structure_summary,
    file.path(out_dir, "Enveda_structure_summary_microbiomeMASST.tsv"),
    sep = "\t"
  )

  cat("Structures in summary:", nrow(structure_summary), "\n")
}

summary_row <- data.table(
  library              = "enveda",
  spectra_queried      = n_spectra_total,
  spectra_matched      = n_spectra_matched,
  pct_spectra          = round(pct_spectra, 2),
  structures_queried   = n_structures_total,
  structures_matched   = n_structures_matched,
  pct_structures       = round(pct_structures, 2)
)

fwrite(
  summary_row,
  file.path(out_dir, "enveda_microbiomeMASST_summary.tsv"),
  sep = "\t"
)

cat("\nWritten to:", out_dir, "\n")
