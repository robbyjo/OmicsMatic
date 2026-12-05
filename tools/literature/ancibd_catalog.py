"""Review ancient DNA relatedness methods against each DOI and qualify the ancIBD 0.5 commands."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import alphafold_remaining_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "a95806fbde35d89f387c6b8dd94ef81701d2d285"
DIR = "docs/literature/ancibd/"
REGISTRY, SOURCE, QUAL = (DIR + n for n in ("REGISTRY.json", "SOURCE-ROLES.json", "ORIGINAL-PAIR.json"))
HANDOVER = previous.HANDOVER
NOTICE = "ancibd-relatedness-notice"
GUIDE = "literature/ancibd/STUDY-ROLES.md"
ENTRY = "src/main/java/org/jlinalg/cli/AncIbdCli.java"
SCOPE = ("Run the original ancIBD 0.5 HMM for one ordered pair on a supplied autosomal HDF5. "
         "The native summary counts segments and calculates lengths by ordered pair at supplied cM thresholds.")
P071_REPORT = dict(url="https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/41586_2025_9799_MOESM2_ESM.pdf",
                   sha256="be6598e5d455e83554d0b1c951e5d4faa0459a901a4fe2a1d1b656a166375d58",
                   locator="Nature Reporting Summary, PDF page 2, software and code")
P078_NOTE = dict(url="https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27",
                 sha256="c2099178eba1002870df19d4e15e21ae0ddd4fb5710ae9de431fa6a3366dac34",
                 locator="Supplementary Notes, PDF pages 27–30", receipt=DIR + "P078-METHODS-GCS.json")
NEW = {
    "ibis": ("IBIS", r"(?-i:\bIBIS\b)", "Detect IBD segments from diploid genotypes without phasing"),
    "ibdseq": ("IBDseq", r"\bIBDseq\b", "Detect IBD segments through marker likelihood ratios"),
    "ped-sim": ("ped-sim", r"\bped[-‐‑– ]?sim\b", "Simulate inherited segments through pedigrees"),
    "germline-ibd": ("GERMLINE", r"(?-i:\b(?:GERMLINE|Germline)\b)(?![ -]*2\b)", "Detect shared haplotype segments"),
    "germline2": ("GERMLINE 2", r"\bGERMLINE[ -]*2\b", "Detect IBD segments in phased genotype data"),
    "read-kinship": ("READ", r"(?-i:\bREAD\b)(?:\s+v\.?\s*2\b)?", "Estimate degrees of relatedness from ancient DNA mismatch rates"),
    "lcmlkin": ("lcMLkin", r"\blcMLkin\b", "Estimate kinship from genotype likelihoods in low-coverage samples"),
    "kin": ("KIN", r"(?-i:\bKIN\b)", "Estimate relatedness in low-coverage ancient DNA with a hidden Markov model"),
}
# Primary body index, version, role, recorded operation, and limits of the evidence.
ROLES = {
    ("ancibd", "P071"): (23, "0.5", "Find extended sharing and confirm relatives in ancient China",
        "The authors ran ancIBD on chromosome-merged GLIMPSE2 imputed data from individuals above 0.5× coverage. They counted and summed segments longer than 12 cM to check close kinship.",
        "The Reporting Summary identifies 0.5. The Methods describe genotype posterior probability above 0.99, a 0.0075 gap and blocks with more than 220 SNPs. Exact historical inputs and masks are required to repeat the HMM."),
    ("ancibd", "P078"): (9, "0.5", "Detect and benchmark identity-by-descent segments in ancient genomes",
        "The method paper compared ancIBD against other callers on downsampled data, screened imputed ancient Eurasian genomes and summarized the counts and lengths of segments for each pair.",
        "Paragraph 56 gives version 0.5. The original HMM matched on the authors' public chromosome controls. The native summary was checked against the entire released segment table and published pair summaries."),
    ("read-kinship", "P071"): (23, "2", "Estimate close kinship from normalized pairwise mismatches",
        "READ v.2 estimated pairwise P0 across the genome, normalized by the median for each analysis group. The authors used a block jackknife to estimate uncertainty and a separate window width to distinguish siblings from parent–offspring pairs.",
        "The paper separates the whole-genome estimate, 50-Mbp jackknife blocks and 20-Mbp relationship-discrimination windows. The READ runtime awaits qualification."),
    ("lcmlkin", "P071"): (24, None, "Confirm kinship using genotype likelihoods",
        "The authors called genotype likelihoods with the lcMLkin SNPbam2vcf.py script at frequency-filtered, LD-pruned variants. lcMLkin estimated k0, k1 and k2 and the coefficient k1/2 + k2 to classify related pairs.",
        "PLINK supplied LD pruning. The lcMLkin runtime awaits qualification."),
    ("kin", "P071"): (23, None, "Check close kinship with a hidden Markov model",
        "KIN independently tested relationships through the second degree in the Huangchengtai samples. The authors compared the close-kinship classifications with READ, lcMLkin and segment sharing from ancIBD.",
        "The KIN runtime awaits qualification."),
    ("kin", "P025"): (30, None, "Infer kinship among ancient human specimens",
        "KIN analyzed 1240k on-target sites in specimens above 0.05× coverage, using contamination estimates from AuthentiCT or hapCon_ROH. The authors merged specimens assigned to the same individual and reran the analysis.",
        "Reproduction requires the matching target sites, coverage and contamination inputs. The KIN runtime awaits qualification."),
    ("ibis", "P078"): (12, None, "Benchmark an unphased IBD caller against ancIBD",
        "IBIS screened for few opposing homozygotes in downsampled ancient diploid data. The authors evaluated its segment recall and precision as coverage decreased.",
        "Measured comparator in the source study. The IBIS runtime awaits qualification."),
    ("ibdseq", "P078"): (13, None, "Benchmark a likelihood-based IBD caller",
        "The authors ran IBDseq on downsampled empirical ancient genomes. They compared the precision and recall of its cumulative marker-likelihood segment calls across coverage settings.",
        "Measured comparator in the source study. The IBDseq runtime awaits qualification."),
    ("ped-sim", "P078"): (14, None, "Simulate IBD sharing for relatives of known degrees",
        "ped-sim produced 100 replicates per relationship class for Figure 3b. The authors compared simulated counts and summed genetic lengths with the empirical ancIBD summaries in Figure 3a.",
        "The simulator has a distinct role from the caller and native summary. Its runtime awaits qualification."),
    ("germline-ibd", "P078"): (21, None, "Benchmark the original GERMLINE segment caller",
        "The authors compared GERMLINE on phased data in their coverage and segment-length benchmark. The Supplementary Notes distinguish its runs and performance from GERMLINE 2.",
        "The primary supplement documents execution and includes settings yielding few or no calls. The GERMLINE runtime awaits qualification."),
    ("germline2", "P078"): (21, None, "Benchmark the GERMLINE 2 segment caller",
        "The authors separately tested GERMLINE 2 on phased data in their segment-detection comparison. The Supplementary Notes report its results alongside the original GERMLINE.",
        "The number 2 identifies the comparator. The GERMLINE 2 runtime awaits qualification."),
}
EXCLUDED = {
    ("kin", "P078"): "The paper discusses the type of relative KIN can identify and its coverage requirements without reporting a KIN run.",
    ("read-kinship", "P169"): "READ denotes TCGA rectum adenocarcinoma in a cancer cohort list.",
    ("germline-ibd", "P116"): "Germline describes the DNA samples.",
    ("germline-ibd", "P168"): "Standard Germline Exome identifies the sequencing assay.",
    ("germline-ibd", "P172"): "Germline describes inherited loss-of-function mutations.",
    ("germline-ibd", "P208"): "DRAGEN Germline identifies the DRAGEN pipeline.",
    ("germline-ibd", "P222"): "DRAGEN Germline identifies the DRAGEN pipeline.",
    ("germline-ibd", "P230"): "Exome Germline Single Sample identifies an exome analysis workflow.",
}


def totals():
    old = previous.totals()
    return dict(old, observations=old["observations"] + 9, reviewed_uses=old["reviewed_uses"] + 11,
                pending_uses=old["pending_uses"] - 2, provider_definitions=old["provider_definitions"] + 8,
                named_labels=old["named_labels"] + 8, missing_labels=old["missing_labels"] + 7,
                scoped_families=old["scoped_families"] + 1, upstream=old["upstream"] + 1)


def census(papers, cache, selected):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    patterns = {tid: re.compile(tool["pattern"], re.I) for tid, tool in selected.items()}
    found = {tid: {} for tid in selected}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Frozen article differs: " + paper["pmcid"])
        rows = list(paragraphs(ET.fromstring(raw)))
        pid = paper["paper_id"]
        for tid, pattern in patterns.items():
            anchors = []
            for row in rows:
                match = pattern.search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(),
                                        matched_text=match[0]))
            if not anchors:
                continue
            key = tid, pid
            entry = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"], named_paragraphs=anchors)
            if key in EXCLUDED:
                entry.update(review_disposition="context-only", scope=EXCLUDED[key])
            else:
                require(key in ROLES, "Unreviewed mention: " + str(key))
                primary, version, role, summary, scope = ROLES[key]
                require(any(a["paragraph_index"] == primary for a in anchors), "Missing primary paragraph: " + str(key))
                entry.update(primary_paragraph_index=primary, role=role, use_summary=summary, scope=scope,
                             version_reported=version, review_disposition="direct")
                if pid == "P071":
                    entry["additional_source"] = P071_REPORT
                if pid == "P078" and tid in ("germline-ibd", "germline2", "ibis", "ibdseq"):
                    entry["additional_source"] = P078_NOTE
            found[tid][pid] = entry
    require({(t, p) for t, records in found.items() for p in records} == ROLES.keys() | EXCLUDED.keys(),
            "Census of direct and excluded paper mentions changed")
    return dict(checked_papers=len(papers), full_cohort_census=sorted(selected),
                candidate_rule="Search article body paragraphs after removing citation markers. GERMLINE uses proper-name capitalization and excludes GERMLINE 2. READ, IBIS and KIN require uppercase acronyms. Review matched contexts individually.",
                roles=found)


def verify_controls():
    def read(name):
        return json.loads((ROOT / DIR / name).read_bytes())
    original, build, native = (read(n) for n in ("ORIGINAL-PAIR.json", "BUILD.json", "NATIVE-SUMMARY-CONTROLS.json"))
    require(original["original_release"] == "0.5" and original["source_archive_sha256"] == build["source_archive_sha256"]
            == native["source_archive_sha256"] == "3a28d083197f39b2179c4cfeac5701958119778d756e4140ae6b281501ec281f",
            "Unexpected upstream release")
    require(original["packaged_jar_sha256"] == build["jar"]["sha256"] and build["passed_tests"] == 4, "Build differs")
    cases = original["cases"]
    columns = ["Start", "End", "StartM", "EndM", "length", "lengthM", "ch", "iid1", "iid2"]
    for name in ("chromosome3_release_test", "chromosome20_author_hdf5"):
        item = cases[name]
        require(item["adapter_exit"] == 0 and item["nonempty_original"] and item["original_and_packaged_bytes_identical"]
                and item["original_columns_checked"] == columns, "Upstream HMM comparison differs")
    require(cases["chromosome3_release_test"]["release_numerical_assertion_passed"], "Upstream numerical assertion differs")
    for name in ("missing_iid", "missing_af"):
        item = cases[name]
        require(item["exit"] == 2 and item["results_absent"] and item["warning_present"], "Input rejection differs")
    require(native["input_rows"] == 2160 and native["exact_ordered_pair_and_count_checks"]
            and len(native["comparisons"]) == 4
            and all(c["maximum_absolute_difference_cm"] < 1e-12 for c in native["comparisons"]), "Native summary differs")
    item, = read("P078-METHODS-GCS.json")["objects"]
    require(item["full_generation_readback_verified"] and item["sha256"] == P078_NOTE["sha256"]
            and item["source"] == P078_NOTE["url"].split("#")[0], "Original Supplementary Notes differ")


def transition(cache):
    verify_controls()
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor differs")
    tool = next(t for t in tools if t["id"] == "ancibd")
    definition = next(t for t in registry if t["id"] == "ancibd")
    require(tool["implementation_status"] == definition["current_coverage"] == "missing"
            and tool["papers"] == ["P071", "P078"], "ancIBD predecessor differs")
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_scope=SCOPE,
                implementation_source=ENTRY, current_documentation=DIR + "NATIVE.md", current_qualification=QUAL,
                native_component_command="ancibd summarize", native_component_source="src/main/java/org/jlinalg/cli/AncIbdSummary.java",
                native_component_qualification=DIR + "NATIVE-SUMMARY-CONTROLS.json", native_component_papers=["P078"],
                native_component_family_credit=0, public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_upstream_family_credit=1, new_native_family_credit=0,
                validation_note="Two original HMM author controls, input failures and original summary comparisons. The P078 released segments provide a separate postprocessing comparison.")
    selected = {"ancibd": tool}
    for tid, (name, pattern, role) in NEW.items():
        require(all(t["id"] != tid for t in registry + tools), "Duplicate tool: " + tid)
        note = "The study operation is source-reviewed. This tool awaits runtime qualification."
        definition = dict(id=tid, name=name, pattern=pattern, role=role, current_coverage="missing", existing_source=None, coverage_note=note)
        members = sorted(pid for tool_id, pid in ROLES if tool_id == tid)
        item = dict(definition, papers=members, paper_count=len(members), implementation_status="missing",
                    implementation_source=None, implementation_scope=note, validation_note=note)
        registry.append(definition)
        tools.append(item)
        selected[tid] = item
    source = census(papers, cache, selected)
    groups = []
    for tid, item in selected.items():
        records = {p: r for p, r in source["roles"][tid].items() if r["review_disposition"] == "direct"}
        require(set(records) == set(item["papers"]), "Paper membership differs")
        for paper in papers:
            if paper["paper_id"] not in records:
                continue
            record = records[paper["paper_id"]]
            anchor = next(a for a in record["named_paragraphs"] if a["paragraph_index"] == record["primary_paragraph_index"])
            prior = [u for u in paper["tools"] if u["tool_id"] == tid]
            if tid in NEW:
                require(not prior, "Duplicate paper use")
                paper["tools"].append(dict(tool_id=tid, tool=item["name"], usage_context="analysis-method-description",
                    evidence_paragraph_sha256=anchor["paragraph_sha256"], evidence_source_kind="primary-jats",
                    evidence_locator=paper["fulltext_url"] + " (article body paragraph " + str(anchor["paragraph_index"]) + ")"))
            else:
                require(len(prior) == 1 and prior[0]["evidence_paragraph_sha256"] == anchor["paragraph_sha256"],
                        "Previous evidence anchor differs")
        groups.append((item, review_uses(papers, ledger, tid, records, SOURCE)))
        for paper in papers:
            if paper["paper_id"] not in records:
                continue
            use = next(u for u in paper["tools"] if u["tool_id"] == tid)
            review = next(r for r in ledger["reviews"] if r["tool_id"] == tid and r["pmcid"] == paper["pmcid"])
            if tid in NEW:
                review.update(evidence_source_kind="primary-jats", evidence_locator=use["evidence_locator"], usage_context=use["usage_context"])
            if "additional_source" in records[paper["paper_id"]]:
                for target in (use, review):
                    target["additional_study_evidence"] = records[paper["paper_id"]]["additional_source"]["url"]
        item["source_roles_reviewed"] = len(records)
        item["source_role_qualification"] = SOURCE
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, distinct_named_tools=len(tools), implementation_status_counts=dict(counts),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers), reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=expected["pending_uses"], ancibd_qualification=QUAL, ancient_relatedness_roles=SOURCE)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], upstream=expected["upstream"],
                                               including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated totals differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY, SOURCE], [papers, tools, summary, ledger, registry, source])}
    notice = ("Ancient human relatedness and identity-by-descent tools",
              f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "The original ancIBD 0.5 pair caller and native segment summary qualify one family. Eight additional relatedness, comparison and simulation tools have reviewed published uses.",
              "Supply phased autosomal HDF5 and the corresponding allele frequencies for the HMM. For the summary, supply original segment rows and check the study's threshold definitions. Eight reviewed tools await runtime qualification.",
              GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice, guide_label="Study roles, sources and command scope"))
    handover = before[HANDOVER].decode()
    for a, b in [("**277 tool families**", "**278 tool families**"), ("220 upstream integrations", "221 upstream integrations"),
                 ("2,849 paper–tool observations, 2,789 have individually reviewed sources and 60 await review",
                  "2,858 paper–tool observations, 2,800 have individually reviewed sources and 58 await review"),
                 ("492 named tools, including 194 missing labels", "500 named tools, including 201 missing labels"),
                 ("[Effective registry](alphafold-remaining/REGISTRY.json)", "[Effective registry](ancibd/REGISTRY.json)"),
                 ("\n\nAll 22 AlphaFold", "\n\nancIBD 0.5 passed two original pair-calling controls. Its native summary was compared with the P078 released segment table. Eight additional tools were identified across three human relatedness studies. [Tool roles and outstanding integrations](ancibd/STUDY-ROLES.md)\n\nAll 22 AlphaFold")]:
        require(handover.count(a) == 1, "Handover baseline differs")
        handover = handover.replace(a, b)
    after[HANDOVER] = handover.encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
