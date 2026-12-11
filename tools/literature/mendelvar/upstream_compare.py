"""Compare private original MendelVar outputs against public expected records without exporting annotations."""
import argparse
import csv
from collections import Counter
import hashlib
import json
from pathlib import Path


def read(path):
    with path.open(encoding="utf8", newline="") as file:
        reader = csv.reader(file, delimiter="\t")
        header = next(reader)
        data = list(reader)
    return header, data


def describe(header, rows):
    col = {name: header.index(name) for name in ("ID", "gene_name", "hgnc_id")}
    return {"disease_rows": len(rows), "loci": len({r[col["ID"]] for r in rows}),
            "gene_symbols": len({r[col["gene_name"]] for r in rows}),
            "hgnc_ids": len({r[col["hgnc_id"]] for r in rows}),
            "locus_gene_pairs": len({(r[col["ID"]], r[col["hgnc_id"]]) for r in rows})}


def main(archive, direct, packaged):
    result = {}
    for case in ("yap", "thyroid", "boundary"):
        path = direct / ("direct-2020-" + case) / "disease_overlap.txt"
        header, original = read(path)
        other = packaged / case / "disease_overlap.txt"
        header2, replay = read(other)
        if header != header2 or original != replay:
            raise ValueError(f"Java adapter and direct original run differ for {case}")
        result[case] = describe(header, original)
        result[case]["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        result[case]["direct_adapter_ordered_table_equal"] = True
        if case == "yap":
            eh, expected = read(archive)
            if eh != header:
                raise ValueError("Different public archive and original output headers")
            archived_rows = Counter(map(tuple, expected))
            local_rows = Counter(map(tuple, original))
            absent = archived_rows - local_rows
            extra = local_rows - archived_rows
            missing_pairs = {(r[0], r[6]) for r in absent}
            extra_pairs = {(r[0], r[6]) for r in extra}
            gaps = [max(int(r[8]) - int(r[3]), int(r[2]) - int(r[9]), 0) for r in absent]
            # Known, independently measured behavior of the checksum-pinned archive.
            # A different mismatch must be investigated rather than being silently admitted.
            if (sum(absent.values()), len(missing_pairs), sum(extra.values()), len(extra_pairs)) != (56, 22, 8, 6):
                raise ValueError("Unexpected change in the archived Yap comparison")
            if min(gaps) != 277 or max(gaps) != 9899 or any(int(r[2]) != 1 for r in extra):
                raise ValueError("Archive differences no longer have the established coordinate pattern")
            result[case]["archive_comparison"] = {
                "archived_row_multiset_equal": local_rows == archived_rows,
                "archived_rows": len(expected), "equal_disease_rows": sum((archived_rows & local_rows).values()),
                "archive_only_rows": sum(absent.values()), "archive_only_pairs": len(missing_pairs),
                "archive_only_disjoint_distance_range_bp": [min(gaps), max(gaps)],
                "original_only_rows": sum(extra.values()), "original_only_pairs": len(extra_pairs),
                "original_only_loci": sorted({r[0] for r in extra}), "original_only_interval_starts": [1]
            }
        if case == "boundary":
            result[case]["CAMTA1_positive_query_ids"] = sorted({r[0] for r in original if r[4] == "CAMTA1"})
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "direct", "packaged"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    main(args.archive, args.direct, args.packaged)
