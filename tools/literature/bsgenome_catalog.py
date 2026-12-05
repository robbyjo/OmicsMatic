"""Qualify native indexed sequence retrieval for the four published BSgenome roles."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import bigwigtowig_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "a525a78a46c805a9387520a56b4d3e04a11a96b0"
SOURCE = previous.SOURCE
DIR = "docs/literature/bsgenome/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "P139-TECHNICAL-STATUS.json"
SCOPE = ("Retrieve the sequence of named, one-based, closed linear ranges in Java from a supplied indexed "
         "FASTA. The command retains range order, names and strand, and validates the index against the reference.")
NOTES = {
    "P013": "The native command supplies reference sequence for named linear intervals. The paper used getSeq on nucleosome ranges. Motif scanning is a separate step.",
    "P051": "The deposited ATAC ranges were used to test the native retrieval step against the original mm10 package. Preserve the source scaffold identifiers and record any explicit UCSC alias translation.",
    "P139": "The source names an hg19 genome data package. Reference sequence retrieval was tested on the public intervals. The publication does not identify the coordinate conversion implementation.",
    "P146": "The reference retrieval command supplies sequence around reported variants. Spectrum fitting and transcript-strand statistics use additional software and inputs.",
}


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def controls():
    b = read(ROOT / (DIR + "NATIVE-BUILD.json"))
    q = read(ROOT / QUAL)
    require(b["passed_tests"] == 11 and b["jar"]["sha256"] == q["native_jar_sha256"], "Qualified JAR differs")
    require(q["original_engine"] == "BSgenome 1.80.0" and q["bioconductor_dependencies"]["BSgenome.Hsapiens.UCSC.hg19"] == "1.4.3"
            and q["study_technical_result"].startswith("PASS,"), "Published control reference differs")
    success, rejected = q["targeted_checks"], q["rejection_checks"]
    require(set(success) == {"strands", "stars", "empty"} and
            set(rejected) == {"mixed-stars", "unknown", "left-outside", "right-outside", "empty-outside", "reversed"}
            and all(v["result"] == "PASS" for v in [*success.values(), *rejected.values()]), "Range behavior differs")
    mouse = read(ROOT / (DIR + "P051-PUBLIC-REFERENCES.json"))
    require(len(mouse["objects"]) == 4 and mouse["genome_data_package"] == "BSgenome.Mmusculus.UCSC.mm10 1.4.3"
            and all(o["full_generation_readback_verified"] for o in mouse["objects"]), "Mouse input recovery differs")


def transition(cache):
    controls()
    before = {n: subprocess.check_output(["git", "show", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == previous.totals(), "Predecessor differs")
    family = "bsgenome"
    tool = next(t for t in inventory if t["id"] == family)
    definition = next(t for t in registry if t["id"] == family)
    source = read(ROOT / SOURCE)
    roles = source["roles"][family]
    require(set(roles) == set(tool["papers"]) == set(NOTES), "Study membership differs")
    require(tool["implementation_status"] == definition["current_coverage"] == "missing", "Family previously credited")
    verify_roles(papers, cache, dict(checked_papers=250, roles={family: roles}), {family: re.compile(definition["pattern"], re.I)})
    rendered = {}
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        use = next(v for v in p["tools"] if v["tool_id"] == family)
        review = next(v for v in ledger["reviews"] if v["tool_id"] == family and v["pmcid"] == p["pmcid"])
        record = roles[pid]
        primary = next(a for a in record["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(review["evidence_paragraph_sha256"] == primary["paragraph_sha256"], "Prior review differs")
        guide = {"P051": DIR + "P051.md", "P139": DIR + "P139.md"}.get(pid, SOURCE)
        for row in (use, review):
            row.update(implementation_scope_note=NOTES[pid], additional_study_evidence=guide)
        rendered[pid] = dict(record, primary=primary, scope=NOTES[pid])

    entry = "src/main/java/org/jlinalg/cli/BsgenomeCli.java"
    definition.update(current_coverage="native-subset-validated", existing_source=entry, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_scope=SCOPE,
                implementation_source=entry, current_documentation=DIR + "NATIVE.md", current_qualification=QUAL,
                public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                validation_note="Original Bioconductor success and rejection controls, public human peak intervals and mouse ATAC input recovery.")
    expected = totals()
    counts = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, bsgenome_qualification=QUAL, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
        upstream=expected["upstream"], including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, inventory, summary, ledger, registry) == expected, "Updated counts differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY], [papers, inventory, summary, ledger, registry])}
    notice = ("Reference sequence retrieval for named genomic ranges",
              f"{expected['papers']} papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} paper–tool observations reviewed · {expected['pending_uses']} pending · "
              f"{expected['missing_labels']} missing tool labels", SCOPE,
              "Use the assembly and exact chromosome identifiers required by the study. The native command checks linear ranges and explicitly reports invalid or missing coordinates.",
              "literature/bsgenome/NATIVE.md", "bsgenome-native-notice", "bigwigtowig-native-notice")
    after.update(publish_review_views(before, META, papers, inventory, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
