Fig. 3b | Pairwise comparisons for feature 25762

The query is the feature 25762 spectrum from group1_B7T72.mzML, scan 4638, in MSV000096589. GNPS2 task a576a2a342764528806f999820ee4633 provides the query. Task bdd2bea069514fa7871cfe517c388df3 provides two enalapril reference spectra at 6.08 and 6.34 min. Node IDs are specific to their tasks. See spectra.tsv for the USIs and task links.

The two pairwise scores describe spectral similarity for the figure. The filtered GNPS2 network directly links 25762 to enalaprilat. It contains no direct edge between 25762 and enalapril.

Run python3 score3b.py to regenerate Figure_3b_comparisons.tsv and matched_peaks.tsv using the two input tables. The calculation takes the square root of the raw peak intensities and normalizes each spectrum to unit length. Candidate peaks may match directly or after applying the difference between spectrum precursor m/z values. The absolute tolerance is 0.02 Da. Greedy one-to-one pairing uses descending intensity product. All peaks, including the precursor, enter the score. Counts excluding the precursor are shown separately. The signed mass difference is the query feature m/z minus the reference feature m/z, calculated before rounding. This describes spectral similarity and mass difference alone.
