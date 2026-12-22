# Replay the figure searches

Download [the graph reference archive](https://zenodo.org/records/25523524/files/microbiomeMASST_reference_v4.zip) from the [study release](https://doi.org/10.5281/zenodo.25523524). Extract it into its own folder. The archive contains the same two scripts as this directory.

To run this checkout, copy `file_info.csv`, `tree_df.csv` and the complete `comparison`, `interface` and `searches` folders from the extracted archive into this directory. From this directory run

```sh
python3 replay_interface.py
```

The replay uses Python 3.9 or later and its standard library. It rebuilds the study graph, applies the archived mapping to eight saved searches and checks both comparison tables. The counts shown in the figures appear in `results/interface/`. The explicit file assignments appear in `results/curated/`. The archive README describes the two mappings.
