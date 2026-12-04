"""Publish the two verified pyBigWig workflows against the frozen 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import gatk_germline_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "4273ef32ba3fd38a1f99bbb2b8fffcb2629136ab"
DIR = "docs/literature/pybigwig-studies/"
QUAL, REGISTRY, SOURCE = (DIR + n + ".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/PyBigWigCli.java"
GUIDE = "pybigwig-studies.md"
NOTE = "Native indexed BigWig means with raw and zoom access, full-width sliding windows and unstranded LaDDR v1.0.0 depth-scaled coverage."
ACTION = "Match the track chromosome names and lengths. Choose default zoom or exact means explicitly for the fly comparison. Check uncovered bins and supply the original median for cohorts above 1,024."
ROLES = {
    "P065": (45, "Genome-wide chromatin accessibility",
             "The authors scored γ-KC accessibility with pyBigWig stats in 2,750,893 full 500-base fly-genome windows at 50-base steps.",
             "The deposited track reproduces the window count on seven major dm6 chromosome arms. The paper leaves the pyBigWig version and exact flag unspecified."),
    "P181": (7, "Unstranded RNA coverage matrix preparation",
             "The authors used pyBigWig to compute mean RNA coverage per sample and bin, then scaled it by relative sample depth, added eight and took log₂.",
             "LaDDR v1.0.0 pins pyBigWig 0.3.23 and requests exact means. It uses whole-track header depths and assigns zero to uncovered bins. Later regression and phenotyping are separate.")
}


def totals():
    return dict(prior.totals(), native=47, scoped_families=244, missing_labels=209)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    result = {}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Full text changed")
        doc = ET.fromstring(raw)
        for row in paragraphs(doc):
            match = re.search(r"\bpyBigWig\b",row["match_text"],re.I)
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
    return dict(checked_papers=len(papers), roles={"pybigwig":result})


def transition(cache=None):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(),"Previous catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    group = source["roles"]["pybigwig"]
    q = read(ROOT/QUAL)
    fly = q["fly"]
    require(fly["window_count"]==2750893 and fly["checked_in_each_mode"]==2773 and fly["default_different_from_exact"]>0,
            "Fly comparison differs")
    require(q["geuvadis"]["cells"]==1280 and q["geuvadis"]["maximum_absolute_error"]<1e-13 and
            q["controlled_matrix"]["cells"]==16 and len(q["failure_controls"])==3, "Matrix or failure controls differ")
    reference = read(ROOT/DIR/"REFERENCE-GCS.json")
    require(reference["full_generation_readback"] and len(reference["files"])==4, "Reference verification differs")
    provider = next(t for t in registry if t["id"]=="pybigwig")
    tool = next(t for t in tools if t["id"]=="pybigwig")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==group.keys(),
            "Prior family coverage differs")
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note="Compared both mean modes on the deposited fly track and the Java matrix against the authors’ LaDDR v1.0.0 routine on two public Geuvadis RNA tracks.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=1)
    reviews = {(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:
            continue
        role = group[p["paper_id"]]
        use = next(u for u in p["tools"] if u["tool_id"]=="pybigwig")
        review = reviews[(p["pmcid"],"pybigwig")]
        require(review["evidence_paragraph_sha256"]==role["primary"]["paragraph_sha256"],"Existing review anchor changed")
        fields = dict(analysis_role=role["role"],use_summary=role["use_summary"],implementation_scope_note=role["scope"],
                      source_role_qualification=dict(record=SOURCE,attribution="study text and linked software"))
        review.update(fields)
        use.update(fields)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,pybigwig_study_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=244,native=47,including_existing_adapters=244+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts = "250 papers · 244 validated tool families (47 native, 197 upstream) · 2,575 reviewed observations · 220 pending observations · 209 missing labels"
    notice = ("Native pyBigWig means for fly accessibility and human RNA coverage",counts,NOTE,ACTION,GUIDE,
              "pybigwig-study-notice","gatk-germline-study-notice")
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
