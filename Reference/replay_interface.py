"""Reproduce the two sets of tree counts offline with Python 3.9+."""
from pathlib import Path
from rebuild_graph import build, load, replay, write_rows

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
PANELS = ("2a", "2b", "2c", "3d", "S3b", "S3c", "S3d", "S4b")
# Two intermediate Host nodes lack a printed label in the figures.
UNPRINTED = {("2a", "3"), ("S3c", "3")}
NAMES = {
    "8": "Human (host)", "3384191": "Diet (human)", "3384401": "Human samples",
    "3384320": "Blank", "3384298": "Monoculture QC blank", "17": "Community",
    "18": "Healthy (community)", "23": "Gut", "37": "Medium control (community)",
    "Homo sapiens_healthy": "Healthy (human)", "Homo sapiens_feces": "Human feces",
    "Rattus norvegicus_unknown": "Unknown (rat)"
}


def interface_ids(mapping, key):
    """Use a file-specific entry if present, otherwise the dataset default."""
    dataset, stem = key
    group = mapping.get(dataset)
    if not group:
        return set()
    value = group["e"].get(stem, group["d"])
    if value is None or value == "":
        return set()
    return set(value if isinstance(value, list) else [value])


def main():
    state = build(BASE / "file_info.csv", BASE / "tree_df.csv", OUT / "reference")
    meta, children, groups, inventory, sizes = state
    mapping = load(BASE / "interface/microbiomemasst_map.json")
    tree = load(BASE / "interface/microbiomemasst_tree.json")
    if tree != load(OUT / "reference/microbiomemasst_tree.json"):
        raise ValueError("Archived tree differs from the reconstructed reference.")
    labels, files = [], []
    for panel in PANELS:
        raw = BASE / "searches" / (panel + "_raw.json")
        curated, _, hits = replay(raw, *state, OUT / "curated")
        # Only node IDs in the tree contribute to a plotted branch.
        shown = {}
        for key in sorted(hits):
            shown[key] = interface_ids(mapping, key).intersection(meta)
            explicit = groups.get(key, set())
            if shown[key] == explicit:
                continue
            accession, stem = key
            if explicit or stem in mapping[accession]["e"] or not shown[key]:
                raise ValueError("Unexpected difference for " + str(key))
            reason = ("No valid tree ID for file" if key in inventory else
                      "File absent from reference")
            ids = sorted(shown[key])
            names = [NAMES.get(i, meta[i]["SampleType"]) for i in ids]
            files.append([panel, accession, stem, "Dataset default", reason,
                          " | ".join(names), " | ".join(ids), hits[key]["USI"]])
        displayed, _, _ = replay(raw, meta, children, shown, inventory, sizes,
                                 OUT / "interface")
        print(panel, "root assignments, interface", displayed["1"],
              "curated", curated["1"])
        for node in meta:
            if displayed[node] == curated[node] or (panel, node) in UNPRINTED:
                continue
            labels.append([panel, NAMES.get(node, meta[node]["SampleType"]), node,
                           "Parent" if children[node] else "Direct",
                           displayed[node], curated[node], sizes[node],
                           displayed[node] - curated[node]])
    write_rows(OUT / "figure_labels.csv",
               ["Panel", "Label", "Node ID", "Node type", "Interface matches",
                "Curated matches", "Reference denominator", "Difference"], labels)
    write_rows(OUT / "file_differences.csv",
               ["Panel", "Dataset", "File stem", "Assignment source",
                "Reference status", "Interface labels", "Node IDs",
                "Best matching spectrum USI"], files)
    for name in ("figure_labels.csv", "file_differences.csv"):
        saved = BASE / "comparison" / name
        if saved.read_text(encoding="utf-8") != (OUT / name).read_text(encoding="utf-8"):
            raise ValueError("Replayed results differ from " + name)
    print(len(labels), "printed label differences and", len(files),
          "panel-file differences. See results/.")


if __name__ == "__main__":
    main()
