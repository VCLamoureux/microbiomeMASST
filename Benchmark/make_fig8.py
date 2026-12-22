"""Supplementary Figure 8 (five panels). Draws the figure from small precomputed tables:
  fig8_data.json      panel a: cosine of all qualifying matches (counts per 0.01 cosine)
                      panel b: best-match cosine per retrieved library spectrum (counts per 0.01 cosine)
                      panel c: matched-ion counts of all qualifying matches
                      panel d: % of matches per 0.01 Da precursor delta mass, before the delta filter
  panel_e_thresholds.tsv  panel e: standardized retrieval across thresholds
Usage: python make_fig8.py fig8_data.json panel_e_thresholds.tsv out_prefix"""
import sys, json, csv
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
data, dfile, out = sys.argv[1:4]
D = json.load(open(data)); rows = list(csv.DictReader(open(dfile), delimiter="\t"))
K = ["nacyl_lipids", "bilelib19", "carnitine_synthetic", "enveda"]
LAB = {"nacyl_lipids": "N-acyl lipids", "bilelib19": "Bile acids", "carnitine_synthetic": "Synthetic carnitines", "enveda": "Enveda (negative control)"}
COL = {"nacyl_lipids": "#1b9e77", "bilelib19": "#d95f02", "carnitine_synthetic": "#7570b3", "enveda": "#555555"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
fig = plt.figure(figsize=(7.2, 8.8)); gs = fig.add_gridspec(3, 2)
aA, aB, aC, aD, aE = (fig.add_subplot(g) for g in (gs[0, 0], gs[0, 1], gs[1, 0], gs[1, 1], gs[2, :]))
bar = lambda a, x, y, k: a.bar(x, y, 0.2, color=COL[k], hatch="//" if k == "enveda" else None, edgecolor="#222222" if k == "enveda" else "none", linewidth=0.4)

# a: cosine of all qualifying matches
A = D["cosine_all_qualifying_matches"]; bins = ["%.2f" % (0.70 + 0.01 * i) for i in range(31)]
for k in K:
    t = sum(A[k].values()); aA.step([float(b) for b in bins], [100 * A[k][b] / t for b in bins], where="mid", lw=1.2, color=COL[k], ls="--" if k == "enveda" else "-")
aA.set_xlabel("Cosine similarity"); aA.set_ylabel("Qualifying matches (%)"); aA.set_ylim(bottom=0)

# b: best-match cosine per retrieved library spectrum, 0.05-wide bins (last bin includes 1.00)
B = D["best_match_cosine_per_retrieved_spectrum"]; edges = [0.70, 0.75, 0.80, 0.85, 0.90, 0.95]; hand = []
for i, k in enumerate(K):
    n = sum(B[k].values())
    y = [100 * sum(v for c, v in B[k].items() if e - 1e-9 <= float(c) < (e + 0.05 if e < 0.95 else 1.01) - 1e-9) / n for e in edges]
    assert abs(sum(y) - 100) < 1e-6
    bar(aB, np.arange(6) + 0.5 + (i - 1.5) * 0.2, y, k)
    hand.append(Patch(facecolor=COL[k], hatch="//" if k == "enveda" else None, edgecolor="#222222" if k == "enveda" else "none", linewidth=0.4, label="%s (n = %s)" % (LAB[k], format(n, ","))))
aB.set_xticks(range(7)); aB.set_xticklabels(["0.70", "0.75", "0.80", "0.85", "0.90", "0.95", "1.00"]); aB.set_xlim(-0.1, 6.1)
aB.set_xlabel("Cosine similarity of the best match"); aB.set_ylabel("Retrieved library spectra (%)")
aB.legend(handles=hand, frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0.0, 1.02))

# c: matched fragment ions, all qualifying matches
M = D["matched_ions_all_qualifying_matches"]
for i, k in enumerate(K):
    t = sum(M[k].values()); y = [100 * M[k].get(str(n), 0) / t for n in range(4, 12)] + [100 * sum(v for n, v in M[k].items() if int(n) >= 12) / t]
    bar(aC, np.arange(9) + (i - 1.5) * 0.2, y, k)
aC.set_xticks(range(9)); aC.set_xticklabels([str(n) for n in range(4, 12)] + ["≥12"])
aC.set_xlabel("Matched fragment ions"); aC.set_ylabel("Qualifying matches (%)")

# d: precursor delta mass, all matches before filtering
C = D["precursor_delta_mass_pct_before_filter"]
for k in K:
    xs = sorted(C[k], key=float); aD.plot([float(x) for x in xs], [C[k][x] for x in xs], marker="o", ms=3, lw=1.2, color=COL[k], ls="--" if k == "enveda" else "-")
aD.set_yscale("log"); aD.set_ylim(0.05, 150)
aD.set_xlabel("Precursor delta mass (Da), before filtering"); aD.set_ylabel("Matches (%)")

# e: threshold sensitivity
cs = [0.70, 0.75, 0.80, 0.85, 0.90, 0.95]
for k in K:
    for n, ls in ((4, "-"), (6, ":")):
        y = [float(r["standardized_" + k]) for c in cs for r in rows if abs(float(r["min_cosine"]) - c) < 1e-9 and int(r["min_matched_ions"]) == n]
        aE.plot(cs, y, marker="o", ms=3, lw=1.2, color=COL[k], ls=ls)
aE.set_yscale("log"); aE.set_ylim(0.0003, 200)
aE.set_xlabel("Minimum cosine similarity"); aE.set_ylabel("One-spectrum standardized retrieval (%)")
aE.legend(handles=[Line2D([], [], color="k", ls="-", label="≥4 matched ions"), Line2D([], [], color="k", ls=":", label="≥6 matched ions")],
                frameon=False, fontsize=7, loc="center right", bbox_to_anchor=(1.0, 0.5))
plain = FuncFormatter(lambda v, _: ("%f" % v).rstrip("0").rstrip("."))      # 0.001 ... 100 instead of powers of ten
for a in (aD, aE): a.yaxis.set_major_formatter(plain)
for a, t in zip((aA, aB, aC, aD, aE), ["a  Cosine similarity, all matches", "b  Cosine similarity, best match", "c  Matched fragment ions", "d  Precursor delta mass", "e  Threshold sensitivity"]):
    a.set_title(t, loc="left", fontweight="bold", fontsize=9.6)
fig.tight_layout(); fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=300)
