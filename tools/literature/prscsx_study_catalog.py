"""Publish the PRS-CSx cross-population polygenic scoring workflows against the frozen 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import rseqc_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "ff555044cebf14ba643fdcc5b7768e273cfa9fb1"
DIR = "docs/literature/prscsx-studies/"
QUAL, REGISTRY, SOURCE = (DIR + n + ".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/PrsCsxCli.java"
GUIDE = "prscsx-studies.md"
NOTE = "Pinned upstream cross-population posterior estimation with ancestry-specific weights, native genotype scoring and standardized linear score combination."
ACTION = "Provide one discovery GWAS per ancestry and a matching LD panel. Keep model selection and validation participants disjoint. Use the original reference population for score scaling."
ROLES = {
    "P076": (49, "Cross-population Bayesian polygenic score benchmarking",
             "The authors fitted ancestry-specific weights at four shrinkage settings, standardized the resulting scores, selected the linear combination with the highest target test-set R² and applied it to independent validation samples. They compared 1000 Genomes and UK Biobank LD references.",
             "The authors added European test samples to European discovery statistics through meta-analysis before running PRS-CSx. The adapter accepts the resulting discovery statistics. The benchmark validates the four-setting fit and independent model selection on public example data."),
    "P128": (41, "Multiancestry Alzheimer’s disease polygenic score construction",
             "The authors meta-analyzed the two European discovery sets with GWAMA, ran PRS-CSx with ancestry-matched 1000 Genomes references, and used three sets of posterior weights for unclumped PRSice2 scoring. They standardized scores using the full ADSP sample and transferred that scaling to independent ADGC data.",
             "The paper also describes covariate-adjusted ADGC logistic regression and weighted summation across discovery scores. Users can supply combination weights and ADSP scaling scores. Original ADSP and ADGC individual-level results were not reproduced.")
}
NAMED = {"P076": [2,3,4,11,13,14,15,16,20,21,22,23,24,25,49,51,69,72,79], "P128": [4,41,42]}
RELATED = {"P076": [50], "P128": [43]}


def totals():
    return dict(prior.totals(), upstream=198, scoped_families=246, missing_labels=207, reviewed_uses=2578, pending_uses=217)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    result = {}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Full text changed")
        pid = p["paper_id"]
        named, related = [], []
        for row in paragraphs(ET.fromstring(raw)):
            match = re.search(r"\bPRS[-–‐‑ ]?CSx\b", row["match_text"], re.I)
            index = row["paragraph_index"]
            if not match and index not in RELATED.get(pid, []):
                continue
            anchor = dict(section=row["section"], paragraph_index=index,
                          paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            if match:
                anchor["matched_text"] = match[0]
                named.append(anchor)
            else:
                related.append(anchor)
        if not named:
            continue
        require([a["paragraph_index"] for a in named] == NAMED.get(pid), "Unexpected named contexts in " + pid)
        require([a["paragraph_index"] for a in related] == RELATED[pid], "Unexpected adjacent methods in " + pid)
        primary, role, usage, scope = ROLES[pid]
        result[pid] = dict(pmcid=p["pmcid"], doi=p["doi"], xml_sha256=p["xml_sha256"], role=role,
                           primary=next(a for a in named if a["paragraph_index"] == primary),
                           named_paragraphs=named, related_paragraphs=related, use_summary=usage, scope=scope)
    require(result.keys() == ROLES.keys(), "Study contexts differ")
    return dict(checked_papers=len(papers), roles={"prscsx":result})


def transition(cache=None):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(),"Previous catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    group = source["roles"]["prscsx"]
    q = read(ROOT/QUAL)
    runs, scores = q["runs"], q["scoring"]
    require(set(runs) == {"grid","auto","ukbb","demo"} and len(runs["grid"]) == 4, "Missing posterior comparisons")
    for settings in runs.values():
        for populations in settings.values():
            require(len(populations) >= 2 and all(row["variants"] > 0 and len(row["posterior_sha256"]) == 64
                    for row in populations.values()), "Missing ancestry-specific weights")
    require(set(runs["auto"]["auto"]) == {"EUR","AFR","EAS"} and
            scores["train"] == scores["validation"] == 1000 and scores["component_scores"] == 16000 and
            scores["prediction_max_error"] < 1e-10 and scores["supplied_weights_exact"], "Incomplete score comparisons")
    require(set(q["controls"]) == {"missing_runtime","duplicate_ancestry"}, "Missing failure controls")
    reference = read(ROOT/DIR/"REFERENCE-GCS.json")
    require(reference["full_generation_readback"] and len(reference["files"]) == 8 and
            len(reference["benchmark"]["members"]) == 11, "Reference or benchmark recovery differs")
    provider = next(t for t in registry if t["id"]=="prscsx")
    tool = next(t for t in tools if t["id"]=="prscsx")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==group.keys(),
            "Prior family coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note="Posterior files matched direct runs for the four-setting grid, three-ancestry auto fit, UK Biobank panel and original example. Compared genotype scores and held-out predictions with independent NumPy calculations.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    reviews = {(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:
            continue
        role = group[p["paper_id"]]
        use = next(u for u in p["tools"] if u["tool_id"]=="prscsx")
        key=(p["pmcid"],"prscsx")
        anchor=role["primary"]
        fields=dict(analysis_role=role["role"],use_summary=role["use_summary"],implementation_scope_note=role["scope"],
                    evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                    evidence_section=anchor["section"],matched_text=anchor["matched_text"],version_reported_near_name=None,
                    source_role_qualification=dict(record=SOURCE,attribution="study methods"))
        if key in reviews:
            require(reviews[key]["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],"Existing anchor differs")
            reviews[key].update(fields)
        else:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="prscsx",**fields))
        use.update(fields,review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,prscsx_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=246,native=48,upstream=198,including_existing_adapters=246+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts = "250 papers · 246 validated tool families (48 native, 198 upstream) · 2,578 reviewed observations · 217 pending observations · 207 missing labels"
    notice = ("PRS-CSx ancestry-specific weights and polygenic scores",counts,NOTE,ACTION,GUIDE,
              "prscsx-study-notice","rseqc-study-notice")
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
