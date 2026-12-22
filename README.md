# A searchable metadata network graph for microbiome metabolomics
We created microbiomeMASST, a metadata-driven network graph that maps metabolites across 470 available datasets with 144,428 mass spectrometry files from humans, animals, and microbial culture systems. MicrobiomeMASST integrates monocultures, synthetic communities, and host-associated samples across multiple body sites and plants.

<img width="814" height="380" alt="Screenshot 2026-12-22 at 9 25 41 PM" src="https://github.com/user-attachments/assets/566c64c7-9270-4bdb-abff-f2caf696cd5d" />


## Study release

Explore the [microbiomeMASST interface](https://apps.gnps2.org/microbiomemasst). The [versioned data and code release on Zenodo](https://doi.org/10.5281/zenodo.25523524) contains the study inputs, archived search results and analysis outputs. The metadata graph has 1,621 nodes and 1,620 edges.

| Analysis | Starting point | Inputs |
| --- | --- | --- |
| Graph counts for Figs. 2 and 3 and Supplementary Figs. 3 and 4 | [Offline replay](Reference/README.md) | Reference archive on Zenodo |
| Fig. 3a and Supplementary Tables S12–S17 | [Feature 25762](Figures/scripts/boxplots/boxplot_desprolyl_enalapril.R) and [full drug screen](Figures/scripts/03_drug_screen/UCSD_analysis_revised_2_fixed.R) | Drug-screen inputs on Zenodo |
| Fig. 3b | [Pairwise spectral comparisons](Figures/scripts/03_network/pairwise/README.txt) | Included |
| Fig. 4b, Supplementary Fig. 7 and Table S21 | [ACE inhibitor co-occurrence](Figures/scripts/Co-occurrence_ACE_drugs/Cooccurrence_ACE_drugs.R) | Included |
| Fig. 4e,f | [ACE1 activity](Figures/scripts/ACE_activity_enalaprilat/activity_ACE_enalaprilat.R) | Included |
| Supplementary Fig. 8 and Tables S11 and S18–S20 | [Library benchmark](Benchmark/README.md) | Aggregated match counts and figure inputs included |
| CSV interpretation | [Skill v3.0.0](CSV_Skill_v3.0.0/microbiomemasst-interpretation-csv/SKILL.md) and [example CSVs](CSV_Skill_v3.0.0/examples) | The ten evaluation cases are on Zenodo |

### Run the analyses

The study analyses ran on a MacBook Pro with an Apple M2 Max processor, 64 GB of unified memory and macOS Tahoe 26.2. The R scripts can be run with Rscript or [RStudio](https://posit.co/download/rstudio-desktop/).

Run each command block from the repository root in a fresh terminal. Python 3.9 or later supports the offline checks. The benchmark guide lists the additional requirements for reprocessing raw search outputs and plotting Supplementary Fig. 8.

```sh
python3 Benchmark/verify_benchmark.py
python3 Figures/scripts/03_network/pairwise/score3b.py
python3 CSV_Skill_v3.0.0/microbiomemasst-interpretation-csv/scripts/read_nodes_csv.py CSV_Skill_v3.0.0/examples/enalapril.csv --node serum
```

For Fig. 3a, download [the source archive](https://zenodo.org/records/25523524/files/microbiomeMASST_source_files_version_4.zip) and copy its entire `03_drug_screen/input` folder into `Figures/scripts/03_drug_screen/`. Install the R packages data.table, limma, matrixStats and tidyverse. The plotting script is identical to `Figure_3a_feature_25762_v3.R` in the archive and keeps its repository filename.

```sh
cd Figures/scripts/03_drug_screen
Rscript ../boxplots/boxplot_desprolyl_enalapril.R input/UCSD_updated_iimn_2_quant.csv input/UCSD_updated_iimn_2.mgf panel_3a
Rscript UCSD_analysis_revised_2_fixed.R
```

The full screen tests 1,520,320 feature–mixture–community combinations. Results appear in `output_joint_holm/`. The [MZmine batch example](Figures/scripts/Normal_flow_drug_metabolites_workstation.mzbatch) requires local input and output paths.

For Fig. 4, run each script from its data folder. The co-occurrence test uses base R. Plots require networkD3, htmlwidgets, ComplexUpset and ggplot2. The activity analysis requires dplyr, tibble and ggplot2.

```sh
cd Figures/scripts/Co-occurrence_ACE_drugs
Rscript Cooccurrence_ACE_drugs.R
cd ../ACE_activity_enalaprilat
Rscript activity_ACE_enalaprilat.R
```

## Citation and source code

- [Manuscript preprint](https://doi.org/10.64898/2026.02.04.703849)
- [Zenodo data and code, version 1.0.0](https://doi.org/10.5281/zenodo.25523524)
- [Companion graph utilities](https://github.com/robinschmid/microbe_masst/tree/a59bcb584fe74f78267e1082576b617a1841139b). The study-specific adaptations and their source index are in `microbiomeMASST_project_code_v1.zip` on Zenodo.

## License

The code in this repository is available under the [MIT license](LICENSE).
