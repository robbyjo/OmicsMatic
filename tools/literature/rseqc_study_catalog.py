"""Publish the RSeQC alignment, strandness and read-distribution workflows against the frozen 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import pybigwig_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "50b9ad767e4b22bacec1a8c731d50442fecab045"
DIR = "docs/literature/rseqc-studies/"
QUAL, REGISTRY, SOURCE = (DIR + n + ".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/RseqcCli.java"
GUIDE = "rseqc-studies.md"
NOTE = "Native RNA alignment counts, library strandness inference and read-distribution QC independently compared with RSeQC 3.0.1 and 4.0.0."
ACTION = "Use a gene model matching the alignment reference. Check the usable-read denominator and read layout before applying a strandness threshold. The other cartilage exclusion criteria require their own measurements."
ROLES = {
    "P032": (40, "Per-sample RNA sequencing quality control",
             "The authors generated sample QC metrics with RSeQC 3.0.1 alongside FastQC and MultiQC after UMI deduplication of human T-cell RNA alignments.",
             "The passage identifies the package and version. It leaves the individual RSeQC modules and parameters unspecified."),
    "P182": (12, "RNA alignment QC and cartilage sample exclusion",
             "The authors used RSeQC 4.0.0 and excluded cartilage samples when over 30% of reads failed the strandness check, alongside other RNA integrity, mapping and library size criteria.",
             "The command exposes an explicit strict threshold for the unrounded RSeQC failed-to-determine fraction. The article leaves the command line and denominator details unspecified. Intronic tag counts and the other exclusions have separate definitions.")
}
VERSIONS = {"P032":"3.0.1","P182":"4.0.0"}


def totals():
    return dict(prior.totals(), native=48, scoped_families=245, missing_labels=208, reviewed_uses=2576, pending_uses=219)



def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    result = {}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Full text changed")
        doc = ET.fromstring(raw)
        for row in paragraphs(doc):
            match = re.search(r"\bRSeQC\b",row["match_text"],re.I)
            if not match:
                continue
            pid = p["paper_id"]
            para, role, usage, scope = ROLES[pid]
            require(pid not in result and row["paragraph_index"] == para, "Unexpected named context in " + pid)
            anchor = dict(section=row["section"], paragraph_index=para, matched_text=match[0],
                          paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            result[pid] = dict(pmcid=p["pmcid"], doi=p["doi"], xml_sha256=p["xml_sha256"], role=role,
                               primary=anchor, use_summary=usage, scope=scope)
    require(result.keys() == ROLES.keys(), "Study contexts differ")
    return dict(checked_papers=len(papers), roles={"rseqc":result})


def transition(cache=None):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(),"Previous catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    group = source["roles"]["rseqc"]
    q = read(ROOT/QUAL)
    require(q["versions"]==["3.0.1","4.0.0"] and q["public_report_comparisons"]==32 and
            q["controlled_report_comparisons"]==40,"Expected both original releases and all controls")
    require(len(q["public_samples"])==4 and all(r["bam-stat"]["total_records"]>50000 and
            int(r["read-distribution"]["totals"]["assigned_tags"])>0 for r in q["public_samples"].values()),
            "Missing human alignment or distribution comparison")
    reference = read(ROOT/DIR/"REFERENCE-GCS.json")
    require(reference["full_generation_readback"] and reference["derived_bed"]["sha256"]==q["reference_bed_sha256"]
            and reference["derived_bed"]["transcripts"]==q["reference_transcripts"]==6001,"Reference recovery differs")
    for name,row in q["public_samples"].items():
        require(name in reference["original_bundle"]["files"] and
                all(row[k]["layout"]=="paired" for k in ("infer-experiment","infer-experiment -s 1000 -q 0")),
                "Human strandness comparisons differ")
    require(q["controls"]["mixed"]["infer-experiment"]["failed_fraction"]=="NA" and
            q["controls"]["no-usable"]["infer-experiment"]["usable"]=="0",
            "Mixed and empty layouts must have no strandness decision")
    provider = next(t for t in registry if t["id"]=="rseqc")
    tool = next(t for t in tools if t["id"]=="rseqc")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==group.keys(),
            "Prior family coverage differs")
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note="Compared all three native operations with both historical releases on four public human RNA-seq samples, including alternative sampling, mapping quality and mixed-layout controls.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=1)
    reviews = {(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:
            continue
        role = group[p["paper_id"]]
        use = next(u for u in p["tools"] if u["tool_id"]=="rseqc")
        key=(p["pmcid"],"rseqc")
        anchor=role["primary"]
        fields=dict(analysis_role=role["role"],use_summary=role["use_summary"],implementation_scope_note=role["scope"],
                    evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                    evidence_section=anchor["section"],matched_text=anchor["matched_text"],version_reported_near_name=VERSIONS[p["paper_id"]],
                    source_role_qualification=dict(record=SOURCE,attribution="study methods"))
        if key in reviews:
            require(reviews[key]["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],"Existing anchor differs")
            reviews[key].update(fields)
        else:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="rseqc",**fields))
        use.update(fields,review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,rseqc_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=245,native=48,including_existing_adapters=245+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts = "250 papers · 245 validated tool families (48 native, 197 upstream) · 2,576 reviewed observations · 219 pending observations · 208 missing labels"
    notice = ("RSeQC alignment and strandness quality control in human RNA sequencing",counts,NOTE,ACTION,GUIDE,
              "rseqc-study-notice","pybigwig-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,group)],None,notice))
    sums = checksums(before[SUMS])
    for name, data in after.items():
        if name.startswith(DATA+"/"):
            sums[Path(name).name] = hashlib.sha256(data).hexdigest()
    eol = "\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS] = "".join(h+"  "+n+eol for n,h in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    require(not args.apply or args.xml_cache,"Applying the review requires the frozen XML")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
