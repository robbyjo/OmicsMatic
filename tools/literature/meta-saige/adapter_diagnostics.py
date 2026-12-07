"""Exercise the packaged CLI on the publication's real chromosome 7 inputs and failure cases."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def cohorts(work, inputs, trait, ancestry=False, missing_ld=False):
    table = work / (trait + ("-ancestry" if ancestry else "") + ("-absent-ld" if missing_ld else "") + ".tsv")
    header = ["gwas", "marker_info", "ld_prefix"]
    rows = [header + (["ancestry"] if ancestry else [])]
    for i in range(1, 3 if trait == "binary" else 4):
        root = inputs / f"cohort{i}"
        if trait == "binary":
            summary = root / "GWAS_summary" / f"t2d_cohort{i}_step2_res_7.txt"
            ld = root / "LD_mat"
            base = f"cohort{i}_chr_7"
        else:
            summary = root / "GWAS_summary" / f"WB_case1_group{i}_step2_LDL_chr7.txt"
            ld = root / "LD_mat_cont"
            base = f"WB_case1_group{i}_chr7"
        prefix = work / "unavailable_" if missing_ld else ld / (base + "_")
        rows.append([summary, ld / (base + ".marker_info.txt"), prefix] + ([i] if ancestry else []))
    with table.open("x", newline="", encoding="utf-8") as out:
        csv.writer(out, delimiter="\t", lineterminator="\n").writerows(rows)
    return table


def run(args):
    work = args.work.resolve()
    work.mkdir(exist_ok=False)
    inputs, direct = args.inputs.resolve(), args.direct.resolve()
    group = inputs / "groupfiles/UKBexomeOQFE_chr7.gene.anno.hg38_PlinkMatch_v2.txt"
    binary = cohorts(work, inputs, "binary")
    continuous = cohorts(work, inputs, "continuous")
    ancestry = cohorts(work, inputs, "binary", ancestry=True)
    absent = cohorts(work, inputs, "binary", missing_ld=True)
    scratch_source = work / "unverified.R"
    scratch_source.write_text("# Deliberately incorrect release checksum\n", encoding="utf-8")
    std = {"cohorts": binary, "chr": 7, "trait": "binary", "groupfile": group,
           "annotations": "lof,missense_lof", "maf": "0.01,0.001", "genes": "GCK",
           "source": args.runtime.resolve() / "R/MetaSAIGE.R", "r-library": args.runtime.resolve() / "r-library"}
    cases = [
        ("binary-gck", {}, 0),
        ("continuous-npc1l1", {"cohorts": continuous, "trait": "continuous", "genes": "NPC1L1", "maf": "0.01,0.001,0.0001",
                              "annotations": "lof,missense_lof,missense_lof_synonymous"}, 0),
        ("gene-absent-in-panel", {"genes": "GCK,UNSEEN_BY_METASAIGE"}, 0),
        ("ancestry-no-mask", {"cohorts": ancestry}, 2),
        ("entirely-absent-gene", {"genes": "UNSEEN_BY_METASAIGE"}, 2),
        ("wrong-chromosome", {"chr": 8}, 2),
        ("absent-ld", {"cohorts": absent}, 3),
        ("standard-skat", {"r-library": args.standard_library.resolve()}, 3),
        ("missing-source", {"source": work / "absent.R"}, 3),
        ("wrong-source", {"source": scratch_source}, 3),
        ("missing-rscript", {"rscript": work / "absent-Rscript"}, 3),
        ("timeout", {"timeout-seconds": 1}, 2),
    ]
    report = {"jar_sha256": digest(args.jar), "cases": {}}
    for name, changes, expected in cases:
        target = work / name
        command = [args.java, "-jar", str(args.jar), "meta-saige", "run"]
        for key, value in (std | changes | {"out": target}).items():
            command.extend(["--" + key, str(value)])
        p = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        if p.returncode != expected:
            raise ValueError(f"{name} expected exit {expected}, observed {p.returncode}: {p.stdout}")
        status = json.loads((target / "analysis-status.json").read_bytes())
        assert status["exit_code"] == expected and (target / "results.tsv").exists() == (expected == 0)
        rec = {"exit_code": expected, "status": status["status"]}
        if expected:
            warning = (target / "WARNINGS.md").read_text()
            assert ("SKIP3." if expected == 3 else "FAIL2.") in warning
            rec["action"] = warning.strip()
        if name in ("binary-gck", "continuous-npc1l1", "gene-absent-in-panel"):
            fixture = direct / ("ldl-npc1l1" if name == "continuous-npc1l1" else "t2d-gck") / "results.tsv"
            assert (target / "results.tsv").read_bytes() == fixture.read_bytes(), name
            rows = read_rows(target / "results.tsv")
            rec.update({"direct_output_sha256": digest(fixture), "rows": len(rows), "combined_p": rows[-1]["Pval"]})
        if name == "gene-absent-in-panel":
            assert status["status"] == "completed-with-warnings"
            assert (target / "upstream-results.tsv").is_file()
            assert read_rows(target / "mask-coverage.tsv")[-1]["reportable_masks"] == "0"
        if name == "ancestry-no-mask":
            rows = read_rows(target / "upstream-results.tsv")
            assert len(rows) == 1 and rows[0]["Group"] == "Cauchy" and rows[0]["Pval"] == "0.5"
            assert read_rows(target / "mask-coverage.tsv")[0]["reportable_masks"] == "0"
            rec["observed_unreportable_original_combined_p"] = rows[0]["Pval"]
        if name == "wrong-chromosome":
            assert "Input chromosome differs" in (target / "runtime.log").read_text()
        if name == "standard-skat":
            assert "Met_SKAT_Get_Pvalue_Hybrid" in rec["action"]
        if name == "timeout":
            assert "exceeded" in rec["action"]
        report["cases"][name] = rec
        print(name, rec["status"], flush=True)
    report["status"] = "PASS"
    with args.report.open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["jar", "inputs", "direct", "runtime", "standard-library", "work", "report"]:
        parser.add_argument("--" + option, required=True, type=Path)
    parser.add_argument("--java", default="java")
    run(parser.parse_args())
