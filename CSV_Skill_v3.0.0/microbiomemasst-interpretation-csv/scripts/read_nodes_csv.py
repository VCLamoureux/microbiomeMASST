#!/usr/bin/env python3
"""Read a microbiomeMASST node export without inferring results for omitted groups."""

import argparse
import csv
import json
import math
from pathlib import Path


REQUIRED_COLUMNS = {
    "Group",
    "Sample group",
    "MatchedFiles",
    "ReferenceFiles",
    "BestCosine",
    "ExampleUSI",
}
COUNT_COLUMNS = ("MatchedFiles", "ReferenceFiles", "SubtreeMatchedFiles")
SCORE_COLUMNS = ("BestCosine", "Occurrence")


def parse_count(value, column):
    if not value.strip() and column != "MatchedFiles":
        return None
    try:
        count = int(value)
    except ValueError:
        raise ValueError(f"{column} must be a non-negative integer") from None
    if count < 0:
        raise ValueError(f"{column} must be a non-negative integer")
    return count


def parse_score(value, column):
    if not value.strip():
        return None
    try:
        score = float(value)
    except ValueError:
        raise ValueError(f"{column} must be a finite number") from None
    if not math.isfinite(score):
        raise ValueError(f"{column} must be a finite number")
    return score


def read_export(path, node):
    selected_rows = []
    total_rows = 0
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        columns = reader.fieldnames or []
        missing = REQUIRED_COLUMNS.difference(columns)
        if missing:
            raise ValueError(f"missing export columns: {', '.join(sorted(missing))}")
        if len(set(columns)) != len(columns):
            raise ValueError("the export has duplicate column names")

        for row in reader:
            try:
                if None in row or None in row.values():
                    raise ValueError("field count differs from the header")
                for column in COUNT_COLUMNS:
                    if column in row:
                        row[column] = parse_count(row[column], column)
                for column in SCORE_COLUMNS:
                    if column in row:
                        row[column] = parse_score(row[column], column)
            except ValueError as error:
                raise ValueError(f"line {reader.line_num}: {error}") from None

            total_rows += 1
            labels = (row["Group"], row["Sample group"])
            if any(node in label.casefold() for label in labels):
                selected_rows.append(row)

    return {"total_rows": total_rows, "rows": selected_rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", type=Path, help="Downloaded microbiomeMASST node CSV")
    parser.add_argument("--node", default="", help="Substring of a Group or Sample group")
    args = parser.parse_args()
    try:
        result = read_export(args.export, args.node.casefold())
    except (OSError, ValueError, csv.Error) as error:
        raise SystemExit(f"Cannot read microbiomeMASST node CSV: {error}") from None
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
