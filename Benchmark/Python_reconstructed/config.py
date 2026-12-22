# Edit these paths for your machine.
VOLUME        = "inputs/"
SUMMARY_DIR   = "results/masst_hit_rate_summary/"                    # outputs of microbiomeMASST_hit_rate_standardized.R
ENVEDA_HITS   = VOLUME + "masst_result/masst_combined_with_metadata.tsv"  # delta-mass-0, metadata-joined Enveda hits
ENVEDA_RAW    = VOLUME + "masst_result/masst_combined.tsv"           # raw Enveda hits (for the pre-filter delta-mass distribution)
FILE_INFO     = "inputs/benchmark_file_index_471.csv"               # microbiomeMASST file table
ENVEDA_META   = "inputs/ms2db_df.tsv"              # Enveda metadata (SCANS, PEPMASS, ADDUCT, ...)
LIBS = [("nacyl_lipids","nacyl_lipids/FASST"),("bilelib19","bilelib19/FASST"),("carnitine_synthetic","carnitine_synthetic/FASST")]
OUT = "./out/"
