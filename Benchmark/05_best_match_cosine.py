"""Supplementary Figure 8a-c source counts: for each library, the cosine and matched-ion distributions of all
qualifying matches and the best qualifying match per retrieved library spectrum.
Qualifying match = delta mass 0, in a microbiomeMASST file (cosine >= 0.70 and >= 4 ions are FASST search settings).
GNPS libraries: qualifying (accession, USI) pairs are taken from <lib>_microbiomeMASST_hits.tsv (output of
masst_hit_rate_gnps_libraries.R); cosine and matched ions come from the per-accession *_matches.tsv files.
Enveda: rows with matched == TRUE in masst_combined_with_metadata.tsv.
Checks: matches kept and spectra retrieved must equal the summary table
(2,834,072/2,698; 3,018,365/2,985; 2,028,447/465; 244,581/7,747).
Usage: python 05_best_match_cosine.py "inputs/" out.json"""
import os, sys, csv, json, collections
csv.field_size_limit(10**9); V, OUT = sys.argv[1], sys.argv[2]
def new(): return {"h": collections.Counter(), "best": {}}
def add(S, acc, c, p):
    S["h"][(round(c, 2), min(p, 15))] += 1
    b = S["best"].get(acc)
    if b is None or (c, p) > b: S["best"][acc] = (c, p)
R = {}
for lib in ["nacyl_lipids", "bilelib19", "carnitine_synthetic"]:
    keys = set()
    with open(os.path.join("results", "masst_hit_rate_summary", lib + "_microbiomeMASST_hits.tsv"), encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t"); ia, iu = h.index("accession"), h.index("USI")
        for l in f:
            p = l.rstrip("\n").split("\t"); keys.add((p[ia], p[iu]))
    S = new(); d = os.path.join(V, lib, "FASST")
    for e in os.scandir(d):
        if not e.name.endswith("_matches.tsv"): continue
        acc = e.name.split("_")[-2]
        with open(e.path, newline="", encoding="utf-8", errors="replace") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                try: x = float(row["Delta Mass"]); c = float(row["Cosine"]); p = int(float(row["Matching Peaks"]))
                except Exception: continue
                if abs(x) > 0 or (acc, row.get("USI") or "") not in keys: continue
                add(S, acc, c, p)
    R[lib] = S
S = new()
with open(os.path.join(V, "masst_result", "masst_combined_with_metadata.tsv"), newline="", encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row.get("matched") != "TRUE" or not (row.get("INCHIKEY") or "").strip() or not row.get("feature_id"): continue
        add(S, row["feature_id"], float(row["cosine"]), int(float(row["matching_peaks"])))
R["enveda"] = S
out = {"cosine_all_qualifying_matches": {}, "best_match_cosine_per_retrieved_spectrum": {}, "matched_ions_all_qualifying_matches": {}}
for k, S in R.items():
    a = collections.Counter(); m = collections.Counter()
    for (c, p), n in S["h"].items(): a["%.2f" % c] += n; m[str(p)] += n
    out["cosine_all_qualifying_matches"][k] = dict(sorted(a.items()))
    out["matched_ions_all_qualifying_matches"][k] = dict(sorted(m.items(), key=lambda t: int(t[0])))
    out["best_match_cosine_per_retrieved_spectrum"][k] = dict(sorted(collections.Counter("%.2f" % round(c, 2) for c, p in S["best"].values()).items()))
    print(k, "matches", sum(a.values()), "retrieved spectra", len(S["best"]))
json.dump(out, open(OUT, "w"), indent=1)
