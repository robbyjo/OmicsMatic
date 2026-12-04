"""Qualify gsMap's annotation-level Cauchy step on published human and mouse spatial scores."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
from urllib.request import urlopen
import xml.etree.ElementTree as ET
import zipfile

ARTICLE = "https://doi.org/10.1038/s41586-025-08757-x"
PREFIX = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12095064.1/"
WORKBOOKS = {
    6: (33576, "8fd73081d79d69432fbc2c2b6542c740ff36a5f487792081841f295515ad3c8d"),
    14: (99941, "f8bb087a65bed0260090dff507eaf942e1798edd00098e08cae4c5d4838fd477"),
    18: (7570394, "47122608639aeadb729b075a1a296b7096086cd60d033650cdd1cccaac0e771e"),
}
TRAITS = {"IQ": "Intelligence", "MCHC": "Mean Corpuscular Hemoglobin Concentration", "Height": "Height"}
COLUMNS = ("annotation", "p_cauchy", "p_median")
LOG_TOLERANCE = 1e-10


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def filename(number):
    return f"41586_2025_8757_MOESM{number}_ESM.xlsx"


def source(directory, number, fetch):
    path = directory / filename(number)
    size, checksum = WORKBOOKS[number]
    if path.is_file():
        data = path.read_bytes()
    else:
        require(fetch, f"Restore the published workbook into {path} or use --fetch.")
        with urlopen(PREFIX + path.name, timeout=60) as stream:
            data = stream.read(size + 1)
    require(len(data) == size and digest(data) == checksum, "Published workbook differs: " + path.name)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as output:
            output.write(data)
    return data


def sheets(data, names):
    """Read source XML values without rounding them or deriving identifiers from floating-point coordinates."""
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        xml = ET.fromstring(z.read("xl/workbook.xml"))
        titles = [s.get("name") for s in xml.findall(".//{*}sheet")]
        require(titles[:len(names)] == names, "Unexpected source worksheet order")
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result = []
        for index, name in enumerate(names, 1):
            rows = []
            with z.open(f"xl/worksheets/sheet{index}.xml") as sheet:
                for _, row in ET.iterparse(sheet):
                    if not row.tag.endswith("}row"):
                        continue
                    values = {}
                    for c in row.findall("{*}c"):
                        value = c.findtext("{*}v")
                        if value is None:
                            continue
                        column = c.get("r").rstrip("0123456789")
                        values[column] = strings[int(value)] if c.get("t") == "s" else value
                    if values:
                        rows.append((int(row.get("r")), values))
                    row.clear()
            result.append(rows)
    return result


def coordinate(row):
    coord = (Decimal(row["A"]), Decimal(row["B"]))
    require(all(x.is_finite() for x in coord), "Nonfinite source coordinate")
    return coord


def parse_human(data):
    labels, scores, published = sheets(data, ["Ext data Fig. 1a", "Ext data Fig. 1b", "Ext data Fig. 1c"])
    require(labels[0][1] == dict(A="Spatial x axis", B="Spatial y axis", C="Cell annotations"), "Label columns differ")
    require(list(scores[0][1].values()) == ["Spatial x axis", "Spatial y axis", *["-log10(Pvalue) for " + t for t in TRAITS]],
            "Human score columns differ")
    annotations = {coordinate(row): row["C"] for _, row in labels[1:]}
    keys = [coordinate(row) for _, row in scores[1:]]
    require(len(keys) == len(annotations) == len(labels)-1 == len(set(keys)) == 1032 and
            set(keys) == annotations.keys(), "Human coordinate join is incomplete or ambiguous")
    groups = set(annotations.values())
    require(len(groups) == 13, "Human tissue count differs")
    outcome = {}
    for col, trait in zip("CDE", TRAITS):
        outcome["human-cs8-" + trait] = [(f"ED1b-row-{i}", annotations[coordinate(r)], r[col]) for i, r in scores[1:]]
    header = published[1][1]
    expected = {}
    unassigned = []
    for i, row in published[2:]:
        values = {t: float(row[next(c for c, name in header.items() if name == title)]) for t, title in TRAITS.items()}
        if row["A"] in groups:
            require(row["A"] not in expected, "Duplicated historical tissue")
            expected[row["A"]] = values
        else:
            unassigned.append(dict(excel_row=i, original_label=row["A"], values=values))
    require(len(expected) == 12 and len(unassigned) == 1, "Historical region label accounting differs")
    details = dict(species="human", section="CS8 embryonic spatial transcriptomics", coordinate_units="unspecified in workbook",
                   x_y_unique_pairs=len(annotations), spot_identity="Source worksheet 1b row; exact-decimal x/y join to labels in 1a.",
                   measured_scale="The published source contains -log10(P); these are figure values with deposited precision.",
                   historical_scale="Figure 1c contains tissue-level -log10(Cauchy P).",
                   historical_target_by_annotation=expected, historical_unassigned_rows=unassigned,
                   input_annotations_without_named_historical_target=sorted(groups-expected.keys()))
    return outcome, details


def parse_mouse(data):
    names = ["Ext data Fig. 5a-b", "Ext data Fig. 5c-d"]
    frames = sheets(data, names)
    outcomes, sections = {}, {}
    for title, sheet, slug, animal, expected_n, distinct in zip(
            names, frames, ["coronal", "sagittal"], [1, 2], [41180, 105933], [41180, 105928]):
        header = list(sheet[1][1].values())
        require(header[:2] == ["Spatial X axis", "Spatial Y axis"] and header[2].endswith("Major brain region")
                and header[3].endswith("-log10(Pvalue) for SCZ"), "Mouse columns differ: " + title)
        outcome = []
        coordinate_counts = Counter()
        for i, row in sheet[2:]:
            coordinate_counts[coordinate(row)] += 1
            outcome.append((f"ED5-{slug}-row-{i}", row["C"], row["D"]))
        require(len(outcome) == expected_n and len(coordinate_counts) == distinct, "Mouse section cardinality differs")
        key = "mouse-" + slug + "-SCZ"
        outcomes[key] = outcome
        sections[key] = dict(species="mouse", merfish_section=slug, individual=animal, worksheet=title,
                             coordinate_units="unspecified in workbook", distinct_x_y=distinct,
                             repeated_coordinate_rows=len(outcome) - distinct,
                             repeated_coordinate_groups=sum(v > 1 for v in coordinate_counts.values()),
                             spot_identity="Original worksheet row; repeated coordinates and literal n/a region labels retained.")
    return outcomes, sections


def supplement_human(data, human):
    rows, = sheets(data, ["Supplementary_Table_3"])
    header = rows[2][1]
    figure = human["historical_target_by_annotation"]
    unassigned = human["historical_unassigned_rows"][0]
    require(set(header.values()) == figure.keys() | {"AM"}, "Table S3 tissue labels differ")
    by_trait = {row["A"]: row for _, row in rows[3:]}
    target = {tissue: {t: float(by_trait[title][column]) for t, title in TRAITS.items()}
              for column, tissue in header.items()}
    for label, values in target.items():
        expected = figure[label] if label in figure else unassigned["values"]
        require(all(abs(v - expected[t]) <= 2e-12 for t, v in values.items()), "Figure and Table S3 differ: " + label)
    human.update(supplementary_table_3_by_annotation=target,
                 supplementary_table_3_corroboration="All 39 values match the figure to 2e-12 on its -log10(P) scale. The separate AM column in Table S3 supplies the tissue label missing from the figure's first numeric row.",
                 study_scope=dict(analyzed_sections=62, analyzed_spots=38562, deposited_figure_1b_spots=1032,
                                  article_xml=PREFIX + "PMC12095064.1.xml",
                                  article_xml_sha256="138102f6f0bfec23e323bdf60537ec3744817fc54148c68c568c321bdbf49541",
                                  interpretation="The paper reports 62 transverse sections. The deposited figure contains only 1,032 spot scores per trait. The per-section inputs and membership underlying each historical aggregate are unverified."))


def write_table(path, header, rows):
    with path.open("xb") as raw:
        stream = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) if path.suffix == ".gz" else raw
        with io.TextIOWrapper(stream, encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="," if path.suffix == ".gz" else "\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)


def prepare(references, work, fetch):
    outcomes, human = parse_human(source(references, 14, fetch))
    supplement_human(source(references, 6, fetch), human)
    mice, mouse = parse_mouse(source(references, 18, fetch))
    outcomes.update(mice)
    work.mkdir(parents=True, exist_ok=False)
    cases = {}
    for case, rows in outcomes.items():
        obs, ldsc = work / (case + ".obs.tsv"), work / (case + ".ldsc.csv.gz")
        frequencies = Counter(label for _, label, _ in rows)
        require("" not in frequencies, "Missing published annotation")
        require(len({r[0] for r in rows}) == len(rows), "Repeated source row")
        logp = [float(r[2]) for r in rows]
        pvalues = [10.0 ** -v for v in logp]
        require(all(math.isfinite(v) and v >= 0 for v in logp) and all(0 < p <= 1 for p in pvalues),
                "Published log-P value cannot be represented as a positive finite probability")
        write_table(obs, ["spot", "annotation"], ((sid, label) for sid, label, _ in rows))
        write_table(ldsc, ["spot", "p"], ((row[0], format(p, ".17e")) for row, p in zip(rows, pvalues)))
        cases[case] = dict(observations=len(rows), annotation_counts=dict(sorted(frequencies.items())),
                           published_log10p_range=[min(logp), max(logp)], generated_p_range=[min(pvalues), max(pvalues)],
                           obs_sha256=digest(obs.read_bytes()), ldsc_sha256=digest(ldsc.read_bytes()))
    manifest = dict(article=ARTICLE, source_workbooks={filename(n): dict(bytes=z, sha256=h, url=PREFIX+filename(n))
                                                       for n, (z, h) in WORKBOOKS.items()},
                    transformation="p = 10**(-published figure value); IEEE binary64; 17 digits after decimal in scientific notation. No clipping, thresholds or zero substitution.",
                    human=human, mouse=mouse, cases=cases)
    (work / "prepared.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def read_result(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        require(set(reader.fieldnames or []) == set(COLUMNS), f"Unexpected result header: {path}")
        rows = list(reader)
    result = {r["annotation"]: {k: float(r[k]) for k in COLUMNS[1:]} for r in rows}
    require(len(rows) == len(result), f"Duplicate output annotation: {path}")
    require(all(0 < p <= 1 for v in result.values() for p in v.values()), f"Invalid Cauchy output: {path}")
    return result


def section_args(work, case, inputs):
    obs, ldsc = work / (case + ".obs.tsv"), work / (case + ".ldsc.csv.gz")
    require(digest(obs.read_bytes()) == inputs["obs_sha256"] and digest(ldsc.read_bytes()) == inputs["ldsc_sha256"],
            f"Prepared study section changed: {case}")
    return ["--section", str(ldsc.resolve()), str(obs.resolve()), "--annotation", "annotation"]


def original(args):
    prepared = (args.work / "prepared.json").read_bytes()
    manifest = json.loads(prepared)
    args.run.mkdir(parents=True, exist_ok=False)
    receipt = dict(prepared_sha256=digest(prepared), upstream_runner_sha256=digest(args.runner.read_bytes()),
                   results={}, historical_comparisons={})
    for case, inputs in manifest["cases"].items():
        dest = args.run / case
        dest.mkdir()
        path = dest / "upstream.csv.gz"
        command = [str(args.python), str(args.runner), *section_args(args.work, case, inputs),
                   "--out", str(path.resolve()), "--workdir", str((dest / "upstream-work").resolve())]
        with (dest / "upstream.log").open("xb") as log:
            subprocess.run(command, cwd=dest, stdout=log, stderr=subprocess.STDOUT, check=True)
        rows = read_result(path)
        require(rows.keys() == inputs["annotation_counts"].keys(), "Upstream groups differ: " + case)
        receipt["results"][case] = digest(path.read_bytes())
        if case.startswith("human-"):
            trait = case.rsplit("-", 1)[1]
            receipt["historical_comparisons"][case] = {
                label: -math.log10(rows[label]["p_cauchy"]) - published[trait]
                for label, published in manifest["human"]["historical_target_by_annotation"].items()}
    (args.run / "upstream.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def qualify(args):
    prepared = (args.work / "prepared.json").read_bytes()
    manifest = json.loads(prepared)
    receipt = json.loads((args.upstream / "upstream.json").read_bytes())
    require(digest(prepared) == receipt["prepared_sha256"], "Upstream and Java study inputs differ")
    args.run.mkdir(parents=True, exist_ok=False)
    cases = {}
    preliminary = {}
    failed = []
    for case, inputs in manifest["cases"].items():
        dest = args.run / case
        dest.mkdir()
        reference = args.upstream / case / "upstream.csv.gz"
        require(digest(reference.read_bytes()) == receipt["results"][case], "Upstream output changed: " + case)
        path = dest / "packaged.csv.gz"
        command = [str(args.java), "-jar", str(args.jar.resolve()), "gsmap-cauchy", *section_args(args.work, case, inputs),
                   "--out", str(path.resolve())]
        with (dest / "packaged.log").open("xb") as log:
            subprocess.run(command, cwd=dest, stdout=log, stderr=subprocess.STDOUT, check=True)
        up, java = read_result(reference), read_result(path)
        require(java.keys() == up.keys() == inputs["annotation_counts"].keys(), "Output group set differs: " + case)
        if args.preliminary_results:
            old = read_result(args.preliminary_results / case / "packaged.csv.gz")
            require(old.keys() == up.keys(), "Preliminary group set differs")
            preliminary[case] = numerical_summary(up, old)
        comparison = []
        for label in sorted(java):
            record = dict(annotation=label, upstream=up[label], packaged=java[label])
            for endpoint in COLUMNS[1:]:
                if abs(math.log10(java[label][endpoint])-math.log10(up[label][endpoint])) > LOG_TOLERANCE:
                    failed.append(dict(case=case, annotation=label, endpoint=endpoint))
            if case.startswith("human-") and label in manifest["human"]["historical_target_by_annotation"]:
                historical = manifest["human"]["historical_target_by_annotation"][label][case.rsplit("-", 1)[1]]
                record.update(published_figure1c_minus_log10p=historical,
                              packaged_minus_published_log_score=-math.log10(java[label]["p_cauchy"])-historical,
                              upstream_minus_published_log_score=-math.log10(up[label]["p_cauchy"])-historical)
            if case.startswith("human-"):
                supplemental = manifest["human"]["supplementary_table_3_by_annotation"][label][case.rsplit("-", 1)[1]]
                record.update(published_table_s3_minus_log10p=supplemental,
                              packaged_minus_table_s3_log_score=-math.log10(java[label]["p_cauchy"])-supplemental,
                              upstream_minus_table_s3_log_score=-math.log10(up[label]["p_cauchy"])-supplemental)
            comparison.append(record)
        cases[case] = comparison
    manifest.update(pinned_upstream_version="1.73.8", upstream_runner_sha256=receipt["upstream_runner_sha256"],
                    upstream_source="https://github.com/JianYang-Lab/gsMap/blob/v1.73.8/src/gsMap/cauchy_combination_test.py",
                    packaged_jar_sha256=digest(args.jar.read_bytes()),
                    validation_tolerance="Absolute difference in log10(P) <= 1e-10, independently for Cauchy and median.",
                    study_version_note="The developer paper published figure-scale scores. Upstream 1.73.8 is the comparison release; the figure workbooks do not establish this version.",
                    historical_source=dict(deposit="https://doi.org/10.5281/zenodo.14744887",
                                           archive="gsMap.zip", member="gsMap/src/gsMap/cauchy_combination_test.py",
                                           sha256="cd3f9714264930e32eeec5d86769fb0c4d5729de25601fb9ab465201c42571f6",
                                           interpretation="The January 2025 archive already contains the strict median + 3 IQR rule and 0 < removed < 20 condition. The archive does not establish the runtime used to generate each figure."),
                    comparisons=cases)
    if preliminary:
        preliminary_sha = digest(args.preliminary_jar.read_bytes())
        require(preliminary_sha == "9795380012feaedac2dfb240f2ad6987b1447ab0b91b2ddac84ac2647a4f29e0",
                "The preliminary CDF diagnostics are specific to the first packaged implementation.")
        manifest["preliminary_package"] = dict(
            sha256=preliminary_sha, metrics_by_case=preliminary,
            original_log10_tolerance=LOG_TOLERANCE, status="Failed the original strict log-scale comparison on human source data.",
            cdf_diagnosis="gsMap uses 1 minus the SciPy CDF when the Cauchy statistic is at most 1e15. On the original Linux environment, NumPy atan and the original Java/libm atan can differ by a single FP64 unit before this subtraction. This changes low-tail probabilities. See the original hex test vectors.",
            source_cdf_examples=[
                dict(case="human-cs8-MCHC", annotation="HEP", statistic_hex="0x1.5701bebcc5d5dp+26",
                     pandas_round_trip_statistic_hex="0x1.5701bebcc5d5dp+26", numpy_atan_hex="0x1.921fb5147ec51p+0",
                     libm_atan_hex="0x1.921fb5147ec52p+0"),
                dict(case="human-cs8-Height", annotation="Meso", statistic_hex="0x1.69f08c0016c97p+45",
                     pandas_round_trip_statistic_hex="0x1.69f08c0016c96p+45", numpy_atan_hex="0x1.921fb54442cbdp+0",
                     libm_atan_hex="0x1.921fb54442cbep+0")])
    historical = [r for rows in cases.values() for r in rows if "published_figure1c_minus_log10p" in r]
    supplemental = [r for rows in cases.values() for r in rows if "published_table_s3_minus_log10p" in r]
    manifest["qualification"] = dict(
        original_upstream_and_packaged_groups=sum(len(rows) for rows in cases.values()),
        compared_endpoints_per_group=list(COLUMNS[1:]),
        failed_checks=failed,
        numerical_agreement_by_case={case: numerical_summary({r["annotation"]: r["upstream"] for r in rows},
                                                              {r["annotation"]: r["packaged"] for r in rows})
                                     for case, rows in cases.items()},
        maximum_absolute_upstream_vs_packaged_log10_difference={
            key: max(abs(math.log10(r["upstream"][key])-math.log10(r["packaged"][key])) for rows in cases.values() for r in rows)
            for key in COLUMNS[1:]},
        historical_comparison_tolerance_log10=1e-6,
        historical_figure_1c_named_targets=len(historical),
        historical_figure_1c_matching_targets=sum(abs(r["packaged_minus_published_log_score"]) <= 1e-6 for r in historical),
        historical_table_s3_named_targets=len(supplemental),
        historical_table_s3_matching_targets=sum(abs(r["packaged_minus_table_s3_log_score"]) <= 1e-6 for r in supplemental),
        historical_comparison_scope="Each delta is recalculated -log10(P) minus the published -log10(P). The one figure row with prose in place of a label remains unassigned there. Table S3 independently labels AM.")
    (args.run / "DEVELOPER-STUDY.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    require(not failed, f"{len(failed)} packaged comparisons failed. All results retained in {args.run}.")


def numerical_summary(reference, candidate):
    statistics = {}
    for endpoint in COLUMNS[1:]:
        metrics = {}
        for label, row in reference.items():
            original = row[endpoint]
            actual = candidate[label][endpoint]
            difference = abs(actual-original)
            metrics[label] = (difference, difference/original, abs(math.log10(actual)-math.log10(original)))
        statistics[endpoint] = dict(
            maximum_absolute=max(x[0] for x in metrics.values()), maximum_relative=max(x[1] for x in metrics.values()),
            maximum_log10=max(x[2] for x in metrics.values()),
            differences_by_annotation={label: dict(absolute=d[0], relative=d[1], log10=d[2]) for label, d in metrics.items()},
            failed_original_tolerance={label: dict(upstream=reference[label][endpoint], packaged=candidate[label][endpoint],
                                                  absolute_difference=d[0], relative_difference=d[1], log10_difference=d[2])
                                       for label, d in metrics.items() if d[2] > LOG_TOLERANCE})
    return statistics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("--references", type=Path, required=True)
    prep.add_argument("--work", type=Path, required=True)
    prep.add_argument("--fetch", action="store_true")
    for stage, required in [("original", ["python", "runner"]), ("qualify", ["java", "jar", "upstream"])]:
        test = sub.add_parser(stage)
        for key in ["work", "run", *required]:
            test.add_argument("--" + key, type=Path, required=True)
        if stage == "qualify":
            test.add_argument("--preliminary-results", type=Path)
            test.add_argument("--preliminary-jar", type=Path)
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare(args.references, args.work, args.fetch)
    elif args.operation == "original":
        original(args)
    else:
        require(bool(args.preliminary_results) == bool(args.preliminary_jar), "Supply both preliminary comparison options together.")
        qualify(args)
