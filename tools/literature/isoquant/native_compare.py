"""Validate the packaged native commands on independent SG-NEx human long-read outputs."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(jar, output, *args):
    subprocess.run(["java", "-jar", str(jar), "isoquant", *map(str, args),
                    "--out", str(output)], check=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--direct", type=Path, required=True, help="Independent IsoQuant 3.5.0 human profile root")
    parser.add_argument("--stats-dir", type=Path, help="Directory with gene.stats and transcript.stats from the usable_reads run")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    results = []
    for profile in ("annotated", "discovery", "remapping", "quantification"):
        direct = args.direct / profile / "observed"
        for feature in ("gene", "transcript", "transcript_model"):
            counts = direct / f"observed.{feature}_counts.tsv"
            tpm = direct / f"observed.{feature}_tpm.tsv"
            if profile == "discovery" and feature != "transcript_model": continue
            if profile == "quantification" and feature == "transcript_model": continue
            options = []
            if profile == "quantification":
                if args.stats_dir is None: continue
                options = ["--normalization-method", "usable_reads", "--stats", args.stats_dir / (feature + ".stats")]
            records = [line for line in counts.read_text().splitlines() if not line.startswith(("#", "_"))]
            dest = run(args.jar, args.out / (profile + "-" + feature), "tpm", "--counts", counts, *options)
            if (dest / "tpm.tsv").read_bytes() != tpm.read_bytes():
                raise ValueError(f"Native TPM differs from original {profile}/{feature}")
            record = dict(profile=profile, feature=feature, feature_rows=len(records), source_counts_sha256=digest(counts),
                          source_tpm_sha256=digest(tpm), native_tpm_sha256=digest(dest / "tpm.tsv"))
            if options:
                record["source_stats_sha256"] = digest(options[-1])
                record["normalization"] = "usable_reads"
            else:
                record["normalization"] = "simple"
            if feature == "transcript_model":
                mapping = direct / "observed.transcript_model_reads.tsv.gz"
                model = run(args.jar, args.out / (profile + "-allocation"), "model-counts",
                            "--mapping", mapping, "--check-counts", counts)
                native_counts = (model / "counts.tsv").read_text().splitlines()[1:]
                if sorted(records) != sorted(native_counts) or (model / "tpm.tsv").read_bytes() != tpm.read_bytes():
                    raise ValueError(f"Native model allocations differ from original {profile}")
                with (model / "counts.tsv.stats").open() as stream:
                    stats = {name: int(value) for name, value in csv.reader(stream, delimiter="\t")}
                record.update(mapping_sha256=digest(mapping), native_model_counts_sha256=digest(model / "counts.tsv"),
                              model_read_statistics=stats)
            results.append(record)
    if len(results) != (9 if args.stats_dir else 7):
        raise ValueError("Missing expected profile")
    receipt = dict(status="PASS", upstream_version="3.5.0", jar_sha256=digest(args.jar), results=results,
                   tpm_feature_rows=sum(r["feature_rows"] for r in results))
    (args.out / "comparison.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
