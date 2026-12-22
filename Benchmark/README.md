# microbiomeMASST reference-library benchmark

This package accompanies Supplementary Tables S11 and S18–S20 and Supplementary Figure 8. It includes the benchmark file index, analysis scripts, compact match counts and the reported table extracts.

## Verify the benchmark offline

Extract the ZIP and open its main folder. With Python 3.9 or later, run

```sh
python3 verify_benchmark.py
```

This checks file integrity and recalculates the rates, threshold grid, negative-control selections and figure distributions using only the Python standard library. The check starts with counts after matching to the benchmark inventory. It does not repeat repository searches, remap each raw match or validate chemical annotations.

* `inputs/benchmark_file_index_471.csv` lists the dataset accession and path for each indexed file.
* `inputs/match_counts.tsv` counts all qualifying matches by library, spectrum, structure group, reported cosine and number of matched fragment ions. A row preserves the score and ion count of the same match. No ion counts are pooled in this input.
* `inputs/queries_by_structure.tsv` gives the number of queried spectra for each retrieved structure. Structures without hits are grouped by their number of queried spectra. Those rows have an empty structure field and give the number of structures in the group.
* The four CSV extracts in `inputs/` contain the S11, S18, S19 and S20 results used for comparison. The check verifies the set of 12 stringent selections, the 50 seeded selections in order, and their hit counts and spectral scores. The USIs and annotation fields in the extracts are archived observations.


## Benchmark scope

The reference-library benchmark used a frozen inventory of 145,174 distinct file paths from 471 datasets. Matching on dataset accession and filename without its extension gives 112,013 distinct keys. The graph release has 144,428 distinct paths from 470 datasets and excludes MSV000091789. Use the benchmark inventory to reproduce the benchmark.

The N-acyl lipid denominator of 851 includes 850 groups with structure identifiers and one unmatched accession, CCMSLIB00016341468. Its cached SMILES field contains the placeholder `#N/A`, which contributes one group to the denominator. The numerator is 659 retrieved groups.

The standard criteria were cosine similarity ≥ 0.70, ≥ 4 matched fragment ions and reported precursor delta mass of 0 Da. The FASST inputs already met the cosine and ion minima. Each stricter threshold pair must be met by the same match.

## Reproduce the five-panel figure

From the extracted folder, use Python 3 with NumPy and Matplotlib.

```sh
python3 make_fig8.py Figure_8_inputs/fig8_data.json Figure_8_inputs/panel_e_thresholds.tsv Supplementary_Figure_8
```

This creates a PDF and PNG. Final artwork has separate typographic edits. The JSON supplies panels a–d. Panels a and c count all qualifying matches. Panel b uses one best cosine per retrieved spectrum. Panel d uses raw counts before filtering by precursor delta mass, provided in `precursor_delta_mass_counts.tsv`. Panel e uses standardized retrieval rates in `panel_e_thresholds.tsv`.

## Check the retrieval rates

* In `S11_spectra_per_structure.tsv` for Supplementary Table S11, each row groups structures with the same numbers of queried and retrieved spectra. Weight each row by its structure count. Any-spectrum retrieval is the fraction of structures with at least one retrieved spectrum. One-spectrum-standardized retrieval is the weighted mean of each row’s retrieved fraction. Multiply both by 100 for percentages.
* `threshold_grid.json` contains 30 combinations per library, including the eight in S18. For example, `0.90_6` denotes cosine ≥ 0.90 and ≥ 6 matched ions. The Enveda result is 12 of 185,015 structures with a hit and 0.0022% one-spectrum-standardized retrieval.
* Supplementary Table S19 includes all 12 stringent structures. S20 uses 50 structures sampled from 5,174 standard-threshold hits with seed 20261117. Script 03 exports the S20 sample and representative spectra. GNPS2 annotation searches and the interpretation of those annotations were separate steps. The supplementary tables contain the reported classifications.

## Optional reanalysis from the FASST exports

The full FASST exports, GNPS metadata cache and Enveda metadata are separate inputs. They are unnecessary for the offline checks above.

Use the extracted folder as the working directory. R requires data.table and jsonlite. Python scripts 01–04 are reconstructions with their shared helpers. The distribution and selection checks used the archived inputs. Use relative paths from the package root and write each analysis to a separate output directory.

1. Use the included `inputs/benchmark_file_index_471.csv` with columns Filepath and MassIVE. Supply `inputs/ms2db_df.tsv` with Enveda metadata. The two-column benchmark index sorted by path and accession with LF line endings has SHA-256 `ceb21dec216a7844be1fd53eba2e472648899b6da7a4864bd016c907b7636046`.
2. Under `inputs/`, supply the FASST folders `nacyl_lipids/FASST`, `bilelib19/FASST` and `carnitine_synthetic/FASST`, and the numbered Enveda TSVs in `masst_result`. For the archived GNPS metadata, use the matching `results/masst_hit_rate_summary/gnps_metadata_cache` directory. Without a cache the R scripts may query GNPS online.
3. Two existing Enveda intermediates are also required in `inputs/masst_result`. The pre-filter table is `masst_combined.tsv`. The zero-delta table `masst_combined_with_metadata.tsv` contains metadata and a matched flag computed with the same inventory. The combined file has a trailing block without feature identifiers. Only attributed records enter the main analysis. Changing the index requires rebuilding the matched flags. The memory-saving Enveda R script produces a reduced table and does not create these two inputs.
4. Run `Rscript R/microbiomeMASST_hit_rate_standardized.R` for the four-library summary, multiplicities and GNPS hit tables. Use Method A, which matches dataset and filename. The other R scripts provide separate checks. `masst_hit_rate_gnps_libraries.R` calculates GNPS rates with its fixed Enveda comparison disabled in this distribution. `combine_masst_tsv_enveda_clean.R` processes the numbered Enveda TSVs and writes to `results/enveda`.
5. Run scripts 01–04 from the package root using `python3 Python_reconstructed/<script>.py`. Script 01 writes `out/threshold_grid.json`. Script 02 uses that output for a quality check of the distributions in `out/benchmark_diagnostics.pdf`. Use `make_fig8.py` for the five-panel figure. Script 03 writes `out/random_sample_50.json`. Script 04 reports precursor classifications across all 1,163,051 metadata records. S11 uses 1,162,794 actually queried spectra.
6. Run `python3 05_best_match_cosine.py inputs/ counts_abc.json` to recover panels a–c. The packaged figure data combine these counts with panel d percentages calculated as each mass-bin count divided by that library’s pre-filter total, multiplied by 100.

Checks on the benchmark included all 9,602 GNPS query files, the complete Enveda query inventory and combined results, the 30 threshold combinations per library, and the reported S19 and S20 selections. The Enveda merge was tested on 550 individual query files. The offline checks exclude the full million-file merge and external annotation searches.
