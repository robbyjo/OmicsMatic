"""Compare all public-study expression cells and gene positions; emit aggregate outcomes only."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

TOLERANCE = 1e-10


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for b in iter(lambda: source.read(4 << 20), b""):
            h.update(b)
    return h.hexdigest()


def delta(a, b):
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("Expression matrix dimensions or finiteness differ")
    maximum, failures = 0.0, 0
    for offset in range(0, len(a), 256):
        diff = np.abs(a[offset:offset+256] - b[offset:offset+256])
        failures += int(np.count_nonzero(diff > TOLERANCE))
        maximum = max(maximum, float(diff.max()))
    return dict(values=a.size, max_absolute_difference=maximum, over_tolerance=failures, tolerance=TOLERANCE)


def read_bed(path):
    table = pd.read_csv(path, sep="\t", float_precision="round_trip", dtype={"#chr":str,"gene_id":str})
    keys = list(table.iloc[:, :4].itertuples(index=False, name=None))
    occurrence = Counter()
    tagged = []
    for k in keys:
        tagged.append(k + (occurrence[k],))
        occurrence[k] += 1
    return tagged, list(table.columns[4:]), table.iloc[:, 4:].to_numpy(dtype=np.float64), sum(n-1 for n in occurrence.values())


def assert_run(path):
    j = json.loads((path / "analysis-status.json").read_text())
    if j.get("exit_code") != 0:
        raise ValueError("Packaged run failed at " + str(path))


def check_bed(study, raw_dir, packaged_root, packaged_dirs, independent=None):
    original, samples, matrix, n_dup = read_bed(study / raw_dir / "blood.expression.bed.gz")
    comparisons = {}
    for which in packaged_dirs:
        folder = packaged_root / which
        assert_run(folder)
        other, s2, values, _ = read_bed(folder / "blood.expression.bed.gz")
        assert s2 == samples and set(original) == set(other)
        positions = {key:i for i,key in enumerate(other)}
        numerics = delta(matrix, values[[positions[k] for k in original]])
        mismatches = [(k, v) for k, v in zip(original, other) if k != v]
        affected = {k[:3] for k, _ in mismatches}
        all_counts = Counter(k[:3] for k in original)
        order = dict(changed_positions=len(mismatches),
                     all_mismatches_at_identical_chr_start_end=all(k[:3] == v[:3] for k, v in mismatches),
                     affected_tied_coordinate_groups=len(affected),
                     affected_group_sizes=dict(Counter(all_counts[pos] for pos in affected)))
        comparisons[which.split("P157-")[-1]] = dict(ordered_keys_equal=original == other, order=order,
                                                     sample_columns_equal=s2 == samples, **numerics)
    report = dict(genes=len(original), samples=len(samples), repeated_gene_coordinate_rows=n_dup, runs=comparisons)
    if independent:
        assert samples == (independent / "samples.txt").read_text().splitlines()
        for name, directory in [("independent_R", independent), ("R_using_original_pyqtl_factors", study/"P157-source-factors-edgeR")]:
            ids = (directory / "genes.txt").read_text().splitlines()
            assert samples == (directory / "samples.txt").read_text().splitlines()
            row = {v:i for i,v in enumerate(ids)}
            oracle = np.memmap(directory / "values.f64", mode="r", dtype="<f8", shape=(len(ids),len(samples)))
            selected = np.array([row[k[3]] for k in original])
            report[name] = dict(runtime=(directory / "runtime.txt").read_text().splitlines(), **delta(matrix, oracle[selected]))
        report["TMM_factors"] = json.loads((study / "P157-factor-comparison.json").read_text())
    return report, original


def model(chromosome_rows, coordinates):
    observed = {gene:chrom + ":" + str(end) for chrom, end, gene in chromosome_rows}
    joint = observed.keys() & coordinates.keys()
    return dict(model_genes=len(observed), released_genes=len(coordinates), common_genes=len(joint),
                exact_reported_chromosome_and_TSS=sum(observed[g] in coordinates[g] for g in joint))


def source_model(gtf):
    opener = gzip.open if gtf.suffix == ".gz" else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            fields = line.rstrip().split("\t")
            if len(fields) != 9 or fields[2] != "transcript":
                continue
            gene = re.search(r'gene_id "([^"]+)"',fields[8]).group(1)
            yield fields[0], int(fields[3] if fields[6] == "+" else fields[4]), gene


def cartilage(study, packaged_root):
    prep = study / "P182-preparation"
    result = json.loads((prep / "preparation.json").read_text())
    expected = pd.read_csv(prep / "displayed-counts.tsv", sep="\t", index_col=0)
    outputs, raw = {}, None
    for name in ("original", "aggregate-rsem", "aggregate-rsem-original"):
        folder = (study if name == "original" else packaged_root) / ("P182-" + name)
        if name != "original":
            assert_run(folder)
        f = folder / "cartilage.rsem_genes_expected_count.txt.gz"
        with gzip.open(f,"rb") as stream:
            content=stream.read()
        if raw is None:
            raw = content
        m = pd.read_csv(f, sep="\t", index_col=0)
        assert m.index.equals(expected.index) and list(m.columns[1:]) == list(expected.columns)
        outputs[name] = dict(all_displayed_counts_equal=bool(np.array_equal(m.iloc[:,1:].to_numpy(),expected.to_numpy())),
                             text_byte_identical_to_direct=(content==raw))
    result["excerpt_aggregation"] = outputs
    result["scope"] = "Reformatted released counts feed the aggregation control. The full 16,993-gene differential-expression comparison is independently deposited downstream output."
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("study", "jar", "packaged-root", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--prior-comparison", type=Path, action="append", default=[],
                   help="Previous checked producer's aggregate result, retained as historical diagnostics")
    a = p.parse_args()
    d = a.study
    producer = json.loads((a.packaged_root / "producer.json").read_text())
    assert producer["sha256"] == digest(a.jar) and len(producer["command_exit_codes"]) == 6
    assert not any(producer["command_exit_codes"].values())
    with ThreadPoolExecutor(max_workers=2) as workers:
        primary_check = workers.submit(check_bed, d, "P157-original-collapsed", a.packaged_root,
                                       ("P157-prepare-expression", "P157-prepare-expression-original"),
                                       d / "P157-independent-edgeR")
        literal_check = workers.submit(check_bed, d, "P157-original-literal-collapsed", a.packaged_root,
                                       ("P157-literal-prepare-expression", "P157-literal-prepare-expression-original"))
        report, keys = primary_check.result()
        raw, _ = literal_check.result()
    src = json.loads((d / "P157-released-coordinates.json").read_text())
    coordinates = src["coordinates"]
    assert all(len(v)==1 for v in coordinates.values())
    models = {name:model(source_model(d / ("P157-gencode-v30-"+name+".gtf")),coordinates)
              for name in ("unstranded","stranded","collapse-only")}
    models["whole_gene_bounds"] = model(source_model(d / "P157-preparation/model.gtf.gz"),coordinates)
    coordinate_gate = model(((k[0],k[2],k[3]) for k in keys),coordinates)
    p157 = dict(preparation=json.loads((d/"P157-preparation/preparation.json").read_text()), primary=report,
                literal_feature_labels=raw, released_cis_rows=src["rows"], reported_coordinates=coordinate_gate,
                model_comparisons=models, historical_normalized_matrix_available=False)
    p182 = cartilage(d, a.packaged_root)
    passes = coordinate_gate["released_genes"] == coordinate_gate["exact_reported_chromosome_and_TSS"]
    passes &= all(r["over_tolerance"]==0 for outcome in (report,raw) for r in outcome["runs"].values())
    passes &= report["R_using_original_pyqtl_factors"]["over_tolerance"] == 0
    passes &= all(r["order"]["all_mismatches_at_identical_chr_start_end"]
                  for outcome in (report, raw) for r in outcome["runs"].values())
    passes &= all(r["all_displayed_counts_equal"] and r["text_byte_identical_to_direct"] for r in p182["excerpt_aggregation"].values())
    final = dict(schema_version=1,status="PASS" if passes else "DIFFERENCES",jar_sha256=producer["sha256"],
                 six_packaged_commands=producer["command_exit_codes"], P157=p157,P182=p182)
    prior_runs = []
    for path in a.prior_comparison:
        old = json.loads(path.read_text())
        if old["jar_sha256"] == final["jar_sha256"] or old["jar_sha256"] in {r["jar_sha256"] for r in prior_runs}:
            raise ValueError("Prior diagnostic must refer to a distinct earlier build")
        prior_runs.append(dict(jar_sha256=old["jar_sha256"],
                               primary_native=old["P157"]["primary"]["runs"]["prepare-expression"],
                               literal_native=old["P157"]["literal_feature_labels"]["runs"]["literal-prepare-expression"]))
    final["earlier_producers"] = prior_runs
    with a.out.open("x") as out:
        json.dump(final,out,indent=2)
        out.write("\n")
    if not passes:
        raise SystemExit("Observed differences are retained in the aggregate report")


if __name__ == "__main__":
    main()
