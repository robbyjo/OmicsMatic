#!/usr/bin/env python3
"""Check public FreeBayes study evidence. Use Python 3.11 or later."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from freebayes_study_compare import grade
from freebayes_study_tables import clinical, par

PAPERS = {
    "P198-tables.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11568759.1/mmc2.xlsx",
                         "8035193d15d7022ae99da88557a4cb1123dfa176647114628cc7b6c047566f54"),
    "P202-supp.pdf": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12808983.1/mmc1.pdf",
                      "68159cd3e47e63fc8192e94a3558a91fa74d579a6b683d1dccccdb0028070a94"),
}


class Skip(Exception):
    pass


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def tables(args):
    """One unavailable supplement should not suppress the independent check."""
    issues = []
    for name, (url, expected) in PAPERS.items():
        try:
            with tempfile.TemporaryDirectory(dir=args.out) as tmp:
                if args.download:
                    path = Path(tmp) / name
                    try:
                        with urllib.request.urlopen(url, timeout=90) as response:
                            path.write_bytes(response.read())
                    except OSError as exc:
                        raise Skip(f"Download unavailable. Use --sources with {url}. {exc}") from exc
                else:
                    path = args.sources / name
                if not path.is_file():
                    raise Skip(f"Supply {path} from {url}.")
                require(digest(path) == expected, f"Wrong file digest. Restore {name} from {url}.")
                if name.startswith("P198"):
                    summary = par(path)
                    x, y = summary["table_S2"], summary["table_S3"]
                    require((x["rows"], x["distinct_positions"]) == (118327, 104528), "S2 count mismatch.")
                    require(x["sex_specific_genotype_count_totals"] == [
                        {"male": 1599, "female": 1603, "sites": 118327}], "S2 category totals differ.")
                    require((y["intervals"], y["unique_sperm_with_any_interval"], y["flagged_intervals"],
                             y["unique_flagged_sperm"]) == (13146, 13012, 798, 795), "S3 count mismatch.")
                else:
                    try:
                        summary = clinical(path)
                    except ImportError as exc:
                        raise Skip("Install PyMuPDF 1.26.5 for the PDF comparison.") from exc
                    x = summary["table_S3"]
                    require(x["contrasts"] == 8 and x["max_abs_odds_ratio_difference"] < 0.00086
                            and x["max_abs_confidence_limit_difference"] < 0.0031
                            and x["max_abs_p_difference"] < 0.0024, "S3 estimates exceed rounding tolerances.")
                write(args.out / (summary["paper"] + "-tables.json"), summary)
                print(f"PASS. {summary['paper']} published table comparison.")
        except (Skip, OSError, KeyError, ValueError, IndexError) as exc:
            code = 3 if isinstance(exc, Skip) else 2
            issues.append(code)
            print(f"{'SKIP3' if code == 3 else 'FAIL2'}. {name}. {exc}", file=sys.stderr)
    print("No donor or clinical genotype calls were tested by these table comparisons.")
    return min(issues, default=0)


def gm12878(args):
    """Compare existing P139 runs with matched original results and published counts."""
    stage = args.stage.resolve()
    require(digest(stage / "P139-panel/phased.vcf") ==
            "8810d863b054d980cec064e2c6bd26007c644add6cc4aed30f2649d3aa52c693",
            "Restore the 100-site public P139 control panel.")
    with tempfile.TemporaryDirectory(dir=args.out) as tmp:
        path = Path(tmp) / "counts.json"
        grade(argparse.Namespace(stage=stage, out=path, jar=args.jar))
        result = json.loads(path.read_bytes())
    require(result["released_targets"] == 100 and
            result["merged_count_additivity"]["RO_AO_equal_sum_of_three_replicates"] == 100,
            "The pooled reference and alternate counts differ from the three replicate sums.")
    result["identical_variant_rows"] = {}
    for sample, count in {"ENCFF981FXV": 94, "ENCFF962FMH": 95, "ENCFF440GRZ": 93, "GM12878-merged": 96}.items():
        # Paths in the reference and command-line header fields may differ.
        def records(folder):
            path = stage / folder / sample / "calls.vcf"
            return [line for line in path.read_bytes().splitlines() if not line.startswith(b"#")]

        direct, adapter = records("P139-direct"), records("P139-original")
        require(len(direct) == len(adapter) == 100, f"{sample} is missing variant records.")
        exact = sum(a == b for a, b in zip(direct, adapter))
        result["identical_variant_rows"][sample] = exact
        if exact < 100:
            print(f"WARNING. {sample} only matched {exact}/100 complete VCF records. Review differences.",
                  file=sys.stderr)
        r = result["datasets"][sample]
        require(r["het_caller"] == r["allele_table_call_exact"] == count, f"{sample} caller mismatch.")
        for key in ("adapter_exact_GT_DP_RO_AO_and_strands", "native_exact_RO_AO",
                    "native_exact_strand_counts", "allele_table_panel_exact"):
            require(r[key] == 100, f"{sample} failed {key}. Check the input and declared assembly.")
    r = result["datasets"]["GM12878-merged"]["published_vs_direct_all"]
    require((r["reference_total_RO_AO"], r["compared_total_RO_AO"], r["exact_RO_AO_pairs"]) == (5527, 25752, 1),
            "Published and reference totals differ from the documented cross-assembly comparison.")
    write(args.out / "P139-comparison.json", result)
    print("PASS. Matched 400 FreeBayes reference/alternate count pairs and strand tuples.")
    print("WARNING. Only 1/100 pooled pairs equals the historical paper counts. Check assembly and processing.",
          file=sys.stderr)
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(required=True)
    public = commands.add_parser("tables", help="compare published P198 and P202 tables")
    public.set_defaults(check=tables)
    source = public.add_mutually_exclusive_group(required=True)
    source.add_argument("--download", action="store_true")
    source.add_argument("--sources", type=Path)
    study = commands.add_parser("gm12878", help="compare existing P139 outputs in a private directory")
    study.set_defaults(check=gm12878)
    study.add_argument("--stage", type=Path, required=True)
    study.add_argument("--jar", type=Path, required=True, help="exact JAR used for these outputs")
    for parser in (public, study):
        parser.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    require(not args.out.exists(), "Choose a fresh --out directory.")
    args.out.mkdir(parents=True)
    return args.check(args)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except FileNotFoundError as exc:
        print(f"SKIP3. Supply all required inputs before comparison. {exc}", file=sys.stderr)
        sys.exit(3)
    except (OSError, KeyError, ValueError, IndexError) as exc:
        print(f"FAIL2. {exc} Verify the study inputs and retry in a fresh directory.", file=sys.stderr)
        sys.exit(2)
