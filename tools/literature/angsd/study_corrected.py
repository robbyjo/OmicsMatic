"""Requalify an installed Java package against archived human X study controls."""
import argparse
import hashlib
import json
import os
import re
import tarfile
from pathlib import Path

import study_empirical as historical

V1_ARCHIVE_SHA = "b33787b3f148cbf7229f059745f88ef6876cfd66f3236eb29e82f221132bfd7e"
V1_MANIFEST_SHA = "0102f26127a765e84ac64bc768c87a9a4a33a891e67351eca8d98ec701fc5f1b"
SUMMARY = "STUDY-P071-CORRECTED.json"
RECEIPT = "STUDY-CORRECTED-RETENTION.json"
ARCHIVE = "P071-corrected-measurements.tar"
PREVIOUS_EXCEPTIONS = {"Method 1 old_llh SE_ML", "Method 1 new_llh SE_ML"}


def read(path):
    return json.loads(path.read_bytes())


def write(path, value):
    with path.open("x") as output:
        json.dump(value, output, indent=2, sort_keys=True)
        output.write("\n")


def checked_member(prior, manifest, relative):
    path = prior / relative
    expected_size, expected_sha = manifest[relative.as_posix()]
    if path.stat().st_size != expected_size or historical.digest(path) != expected_sha:
        raise ValueError("A required historical archive member failed its recorded checksum")
    return path


def run(stage, prior, manifest_path, jar, jar_sha):
    if not re.fullmatch("[a-f0-9]{64}", jar_sha) or historical.digest(jar) != jar_sha:
        raise ValueError("Corrected package does not match the requested SHA-256")
    if historical.digest(manifest_path) != V1_MANIFEST_SHA:
        raise ValueError("Historical member manifest checksum mismatch")
    manifest = read(manifest_path)
    refs = read(checked_member(prior, manifest, Path("public/STUDY-REFERENCES.json")))
    panel_row, = [r for r in refs["objects"] if r["local"] == "ref/HapMapChrX.gz"]
    panel = prior / panel_row["local"]
    if historical.digest(panel) != panel_row["sha256"]:
        raise ValueError("Population frequency panel no longer matches the pinned reference")
    if stage.exists():
        raise FileExistsError("Use an empty private directory for each package qualification")
    os.umask(0o077)
    stage.mkdir(parents=True, mode=0o700)
    java = ["java", "-Xmx3g", "-jar", jar, "angsd"]
    controls = sorted(Path(k).parent for k in manifest if k.endswith("/private-comparison.json"))
    assert len(controls) == 4
    reports = []
    previous_disagreements = set()
    for control in controls:
        original = prior / control
        legacy = read(checked_member(prior, manifest, control / "private-comparison.json"))
        source_count = checked_member(prior, manifest, control / "chrX.icnts.gz")
        old_count = checked_member(prior, manifest, control / "counts/counts.icnts.gz")
        checked_member(prior, manifest, control / "fixed.log")
        assert historical.digest(source_count, True) == historical.digest(old_count, True) == legacy["sha256_decoded_counts"]
        bam_name = control.name + ".bam"
        choices = [Path(k) for k in manifest if Path(k).name == bam_name]
        bam_key, = choices
        bam = checked_member(prior, manifest, bam_key)
        folder = stage / control
        folder.mkdir(mode=0o700, parents=True)
        historical.command(java + ["counts", "--bam", bam, "--revision", "0.935", "--region", historical.REGION,
                                   "--min-mapq", 30, "--min-baseq", 30, "--out", folder / "counts"],
                           folder / "count-java.log")
        counts = folder / "counts/counts.icnts.gz"
        metrics = control / "counts/metrics.tsv"
        assert historical.digest(folder / "counts/metrics.tsv") == manifest[metrics.as_posix()][1]
        warning = control / "counts/WARNINGS.md"
        assert (folder / "counts/WARNINGS.md").exists() == (warning.as_posix() in manifest)
        if warning.as_posix() in manifest:
            assert historical.digest(folder / "counts/WARNINGS.md") == manifest[warning.as_posix()][1]
        if historical.digest(counts, True) != legacy["sha256_decoded_counts"]:
            raise ValueError("Corrected BAM count stream differs from the original")
        historical.command(java + ["estimate", "--counts", counts, "--hapmap", panel, "--seed", 7,
                                   "--threads", 2, "--out", folder / "estimate"], folder / "estimate-java.log")
        try:
            historical.review(folder, source_folder=original, exits=legacy)
        except SystemExit:
            if not (folder / "private-comparison.json").is_file():
                raise
        current = read(folder / "private-comparison.json")
        assert current["outcome"] == legacy["outcome"] and current["informative_sites"] == legacy["informative_sites"]
        assert historical.digest(folder / "estimate/sites.tsv") == manifest[(control / "estimate/sites.tsv").as_posix()][1]
        if current["outcome"] == "multiple_site_source_comparison":
            previous_disagreements.update(legacy["fields_outside_source_tolerance"])
        reports.append(current)
    assert previous_disagreements == PREVIOUS_EXCEPTIONS
    multiple, = [row for row in reports if row["outcome"] == "multiple_site_source_comparison"]
    outside = set(multiple["fields_outside_source_tolerance"])
    low = [row for row in reports if row["outcome"] != "multiple_site_source_comparison"]
    summary = dict(status="PARTIAL" if outside else "PASS", paper="P071", package_sha256=jar_sha,
                   historical_package_sha256=historical.JAR_SHA, historical_archive_sha256=V1_ARCHIVE_SHA,
                   complete_deposited_BAMs_recounted=len(reports), all_decoded_counts_equal_to_original=True,
                   all_site_tables_byte_identical_to_historical_package=True,
                   all_count_QC_metrics_and_warnings_identical=True, mapping_quality=30, base_quality=30,
                   count_region=historical.REGION, seed=7, workers=2, original_ANGSD_revision="0.935",
                   zero_window_warning_controls=sum(r["outcome"] == "zero_site_warning" for r in low),
                   single_window_warning_controls=sum(r["outcome"] == "single_site_warning" for r in low),
                   previously_discordant_fields=sorted(previous_disagreements),
                   previously_discordant_now_matching=len(previous_disagreements - outside),
                   previously_matching_fields_still_matching=14-len(outside - previous_disagreements),
                   multi_window_fields_compared=16, multi_window_fields_matching=multiple["matching_fitted_fields"],
                   remaining_fields_outside_tolerance=sorted(outside),
                   criterion="Unchanged historical source display precision and nonfinite-value rules from study_empirical.py.",
                   scope="Archive technical comparison; no assignment to study individuals or Table S1 rows.")
    write(stage / SUMMARY, summary)
    if outside:
        raise SystemExit("Corrected results retain numerical discrepancies. Consult the aggregate summary.")


def retain(stage, prior_manifest, vault):
    if historical.digest(prior_manifest) != V1_MANIFEST_SHA:
        raise ValueError("Unrecognized historical member manifest")
    prior = read(prior_manifest)
    os.umask(0o077)
    vault.mkdir(mode=0o700, parents=True, exist_ok=True)
    summary = read(stage / SUMMARY)
    files = [stage / SUMMARY]
    for report in sorted((stage / "qualification").glob("*/private-comparison.json")):
        files.append(report)
        outputs = report.parent / "estimate"
        for name in ("results.tsv", "sites.tsv", "WARNINGS.md"):
            p = outputs / name
            if p.is_file():
                files.append(p)
    assert sum(p.name == "private-comparison.json" for p in files) == 4
    inventory = {}
    new_members = {}
    for p in files:
        key = p.relative_to(stage).as_posix()
        entry = [p.stat().st_size, historical.digest(p)]
        if key in prior and prior[key] == entry:
            inventory[key] = {"size":entry[0],"sha256":entry[1],"archive":"v1"}
        else:
            inventory[key] = {"size":entry[0],"sha256":entry[1],"archive":"v2"}
            new_members[key] = entry
    write(vault / "members.json", inventory)
    with tarfile.open(vault / ARCHIVE, "x") as tar:
        for key in sorted(new_members):
            tar.add(stage / key, arcname=key, recursive=False)
    observed = {}
    with tarfile.open(vault / ARCHIVE, "r|") as tar:
        for info in tar:
            assert info.isfile() and info.name in new_members and info.name not in observed
            with tar.extractfile(info) as src:
                observed[info.name] = [info.size, hashlib.file_digest(src, "sha256").hexdigest()]
    assert observed == new_members
    archive = vault / ARCHIVE
    write(vault / RECEIPT, dict(status="PASS", archive=str(archive).replace(str(Path.home()),"~",1),
          archive_sha256=historical.digest(archive), archive_bytes=archive.stat().st_size,
          physical_new_members=len(observed), unchanged_members_restorable_from_v1=len(inventory)-len(observed),
          complete_new_member_readback=True, inventory_sha256=historical.digest(vault/"members.json"),
          historical_member_manifest_sha256=V1_MANIFEST_SHA, historical_archive_sha256=V1_ARCHIVE_SHA,
          corrected_package_sha256=summary["package_sha256"],
          restore="Verify both archive and member manifest SHA-256 values. Extract new v2 members privately. Restore v1-marked paths from STUDY-PRIVATE-RETENTION.json and verify every logical output with the v2 members.json. Restored v1 counts are identical after decompression."))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    commands=p.add_subparsers(dest="command",required=True)
    run_args=commands.add_parser("run")
    for name in ("stage","prior","manifest","jar"):
        run_args.add_argument(name,type=Path)
    run_args.add_argument("jar_sha256")
    store_args=commands.add_parser("retain")
    for name in ("stage","manifest","vault"):
        store_args.add_argument(name,type=Path)
    args=p.parse_args()
    if args.command=="run":
        run(args.stage.resolve(),args.prior.resolve(),args.manifest.resolve(),args.jar.resolve(),args.jar_sha256)
    else:
        retain(args.stage.resolve(),args.manifest.resolve(),args.vault.resolve())
