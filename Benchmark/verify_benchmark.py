"""Recalculate the archived benchmark from compact match counts. Python 3.9+."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import hashlib
import json
import math
import random
import re
import statistics

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "inputs"
PLOTS = ROOT / "Figure_8_inputs"
LIBS = ("nacyl_lipids", "bilelib19", "carnitine_synthetic", "enveda")


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t" if path.suffix == ".tsv" else ",")


def require(ok, label):
    if not ok:
        raise ValueError(f"Mismatch in {label}")


def check_files():
    for line in (ROOT / "SHA256SUMS.txt").read_text().splitlines():
        digest, name = line.split("  ", 1)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    paths, keys, studies = set(), set(), set()
    for r in read(DATA / "benchmark_file_index_471.csv"):
        acc, path = r["MassIVE"], r["Filepath"]
        studies.add(acc)
        paths.add(path)
        keys.add((acc, re.sub(r"\.(mzML|mzXML|mzml|mzxml)$", "", path.rsplit("/", 1)[-1])))
    require((len(studies), len(paths), len(keys)) == (471, 145174, 112013), "benchmark inventory")
    print("Index verified. 471 datasets, 145,174 distinct paths, 112,013 matching keys.")


def compute():
    queries = {k: {} for k in LIBS}
    zero = {k: Counter() for k in LIBS}
    for r in read(DATA / "queries_by_structure.tsv"):
        k, key = r["library"], r["structure"]
        q, n = int(r["queried_spectra"]), int(r["structure_count"])
        if key:
            require(n == 1 and key not in queries[k], "structure counts")
            queries[k][key] = q
        else:
            zero[k][q] += n

    cos = defaultdict(Counter)
    ions = defaultdict(Counter)
    top = defaultdict(dict)
    matches = defaultdict(Counter)
    for r in read(DATA / "match_counts.tsv"):
        k, key, spec = r["library"], r["structure"], r["spectrum"]
        c, p, n = float(r["cosine"]), int(r["matched_ions"]), int(r["matches"])
        require(c >= 0.70 and p >= 4 and n > 0 and key in queries[k], "qualifying matches")
        cos[k][f"{c:.2f}"] += n
        ions[k][str(min(p, 15))] += n
        if k == "enveda":
            matches[key][c, p] += n
        # The best cosine is stored separately for each ion minimum.
        # This prevents combining the cosine of one match with the ions of another.
        best = top[k].setdefault((spec, key), [0.0] * 5)
        for i in range(min(p, 8) - 3):
            best[i] = max(best[i], c)

    results = {}
    dist = json.loads((PLOTS / "fig8_data.json").read_text())
    reference = json.loads((ROOT / "threshold_grid.json").read_text())
    s11 = list(read(DATA / "S11_benchmark.csv"))
    require(len(s11) == len(LIBS), "S11 rows")
    multiplicity = defaultdict(Counter)
    for r in read(ROOT / "S11_spectra_per_structure.tsv"):
        pair = int(r["spectra_queried_per_structure"]), int(r["spectra_retrieved_per_structure"])
        multiplicity[r["library"]][pair] += int(r["structure_count"])
    require(set(multiplicity) == set(LIBS), "S11 library names")
    for k, row in zip(LIBS, s11):
        q = queries[k]
        totals = list(q.values()) + list(zero[k].elements())
        N = len(totals)
        results[k] = {}
        for p in range(4, 9):
            for c in (0.70, 0.75, 0.80, 0.85, 0.90, 0.95):
                code = f"{c:.2f}_{p}"
                m = Counter(s for (_, s), b in top[k].items() if b[p - 4] >= c)
                require(all(count <= q[s] for s, count in m.items()), f"{k} multiplicity")
                res = dict(structures_queried=N, structures_matched=len(m),
                           spectra_matched=sum(m.values()), pct_any=100 * len(m) / N,
                           pct_standardized=100 * math.fsum(v / q[s] for s, v in m.items()) / N)
                results[k][code] = res
                for field, value in res.items():
                    require(math.isclose(value, reference[k][code][field], abs_tol=1e-10),
                            f"{k} {code} {field}")
        main = results[k]["0.70_4"]
        hits = Counter(s for (_, s) in top[k])
        pairs = Counter((n, hits[s]) for s, n in q.items())
        pairs.update((n, 0) for n in zero[k].elements())
        require(pairs == multiplicity[k], f"S11 multiplicities {k}")
        actual = [sum(totals), N, round(statistics.mean(totals), 2), statistics.median(totals),
                  main["structures_matched"], round(main["pct_any"] / 100, 4),
                  round(main["pct_standardized"] / 100, 4)]
        require(actual == list(map(float, list(row.values())[2:])), f"S11 {k}")
        best = Counter(f"{b[0]:.2f}" for b in top[k].values())
        for field, values in (("cosine_all_qualifying_matches", cos[k]),
                              ("best_match_cosine_per_retrieved_spectrum", best),
                              ("matched_ions_all_qualifying_matches", ions[k])):
            require(values == Counter({a: v for a, v in dist[field][k].items() if v}), f"{field} {k}")
        print(f"{k}: {main['structures_matched']:,}/{N:,} groups, "
              f"{main['pct_standardized']:.6f}% standardized retrieval")

    s18 = list(read(DATA / "S18_thresholds.csv"))
    require(len(s18) == 8, "S18 rows")
    for r in s18:
        c, p = re.findall(r"\d+\.\d+|\d+", r["filtering_threshold"])
        code = f"{c}_{p}"
        e = results["enveda"][code]
        for k in LIBS:
            for field, prefix in (("pct_any", "pct_structures_any_"),
                                  ("pct_standardized", "pct_one_spectrum_standardized_")):
                require(round(results[k][code][field], 4) == float(r[prefix + k]), f"S18 {code} {k}")
        require(e["structures_matched"] == int(r["n_structures_enveda"]), "S18 Enveda")
        ratio = round(results["bilelib19"][code]["pct_any"] / e["pct_any"]) if e["pct_any"] else math.inf
        require(ratio == float(r["ratio_bilelib19_to_enveda_any"]), "S18 ratio")

    s19 = list(read(DATA / "S19_stringent.csv"))
    s20 = list(read(DATA / "S20_random_sample.csv"))
    strict = {s: {(c, p): n for (c, p), n in d.items() if c >= .90 and p >= 6}
              for s, d in matches.items()}
    require({s for s in strict if strict[s]} == {r["InChIKey"] for r in s19} and len(s19) == 12, "S19 keys")
    require(random.Random(20261117).sample(sorted(matches), 50) == [r["InChIKey"] for r in s20], "S20 order")
    for r in s19:
        s = r["InChIKey"]
        b = float(r["Best stringent cosine"]), int(r["Best stringent matched ions"])
        require(sum(matches[s].values()) == int(r["Hits (all)"]) and
                sum(strict[s].values()) == int(r["Stringent hits"]) and
                b in strict[s] and b[0] == max(strict[s])[0], f"S19 {s}")
    for r in s20:
        s = r["InChIKey"]
        require(sum(matches[s].values()) == int(r["Hits"]) and
                max(matches[s]) == (float(r["Best cosine"]), int(r["Best matched ions"])), f"S20 {s}")

    mass = defaultdict(Counter)
    for r in read(PLOTS / "precursor_delta_mass_counts.tsv"):
        mass[r["library"]][r["delta_mass_Da"]] += int(r["match_count"])
    for k in LIBS:
        require(mass[k]["0.00"] == sum(cos[k].values()), f"panel d, {k}")
        for x, n in mass[k].items():
            require(math.isclose(100 * n / sum(mass[k].values()),
                                 dist["precursor_delta_mass_pct_before_filter"][k][x]), f"panel d {x}")
    rows = list(read(PLOTS / "panel_e_thresholds.tsv"))
    require(len(rows) == 30, "threshold table")
    for r in rows:
        code = f"{float(r['min_cosine']):.2f}_{r['min_matched_ions']}"
        for k in LIBS:
            for mode, field in (("standardized_", "pct_standardized"), ("any_match_", "pct_any")):
                require(round(results[k][code][field], 4) == float(r[mode + k]), f"threshold {k} {code}")
    print("Passed S11, S18, 12 stringent structures, 50 seeded selections and Figure 8 a–e.")
    print("These checks start from aggregated hits. Repository searches and chemical annotations are separate.")


if __name__ == "__main__":
    check_files()
    compute()
