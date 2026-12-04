"""Publish the source-reviewed EasyQC GWAS filtering and quality-control workflows."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import umi_tools_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "8c2f36f180feb87e814a584cc40ab9e0c3ae14e9"
DIR = "docs/literature/easyqc/"
QUAL, REGISTRY, SOURCE = (DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/EasyQcCli.java"
GUIDE = "easyqc.md"
NOTE = "EasyQC 23.8 allele harmonization with GRCh37 SNP filters, native Wald P, EAF and cohort SE diagnostics, and optional signed positive controls."
ACTION = "Supply a matched positive-strand reference and report INFO availability. For P162, supply known associations to enable the positive-control check. Use each study's reported sample size."
PAPERS = {
    "P150": (43,"23.8","Used EasyQC 23.8 to filter GWAS summary variants against the European 1000 Genomes Phase 3 panel. Removed incompatible, monomorphic, low-frequency, duplicate and multiallelic variants and used the INFO threshold when available.",
             "The GRCh37 filter and alignment were validated on public aggregate summary slices and boundary controls. Source-cohort counts before filtering remain unavailable."),
    "P162": (33,None,"Checked individual cohort summary statistics before meta-analysis, including duplicates, missing values, SNP and indel harmonization, P-Z plots, allele frequencies, SE-N plots and known hypothyroidism associations.",
             "The published checks have executable counterparts. The original cohort files, exact reference, positive-control list and EasyQC release were unspecified or unavailable. Plots use the supplied harmonized cohort data.")
}

def totals():
    return dict(prior.totals(), reviewed_uses=2495,pending_uses=300,scoped_families=242,upstream=196,missing_labels=211)


def census(papers,cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    groups={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"],"Full-text checksum differs")
        tree=ET.fromstring(raw)
        require(any((x.text or "").lower()==p["doi"].lower() for x in tree.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"),"DOI differs")
        for row in paragraphs(tree):
            m=re.search(r"\beasy[ -]?qc\b",row["match_text"],re.I)
            if not m:continue
            pid=p["paper_id"]
            anchor=dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=m[0],
                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            source=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=anchor)
            index,version,use,scope=PAPERS[pid]
            require(pid not in groups and index==row["paragraph_index"],"Additional EasyQC context in "+pid)
            groups[pid]=dict(source,use_summary=use,scope=scope,version=version)
    require(groups.keys()==PAPERS.keys(),"EasyQC study census differs")
    return dict(checked_papers=len(papers),roles={"easyqc":groups})


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    q=read(ROOT/QUAL)
    require(q["original_package"]["version"]=="23.8" and q["tests"]==3 and q["failure_controls"]=={"missing_runtime":3,"mismatched_build":2},"Qualification incomplete")
    for profile in ("P150","P162"):
        require([r["retained"] for r in q["comparison"][profile]["public"]]==[900,900],"Public GWAS comparison differs")
        require(q["comparison"][profile]["controls"][0]["retained"] == (9 if profile=="P150" else 17),"Boundary controls differ")
    ref=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(ref["full_generation_readback"] and len(ref["files"])==7 and ref["generation"],"Public reference readback missing")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Qualified file changed: "+n)
    group=source["roles"]["easyqc"]
    tool=next(t for t in tools if t["id"]=="easyqc")
    require(set(tool["papers"])==group.keys() and tool["implementation_status"]=="missing","Unexpected prior EasyQC coverage")
    provider=next(t for t in registry if t["id"]=="easyqc")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_scope=NOTE,implementation_source=ENTRY,implementation_status=provider["current_coverage"],
        validation_note="Two real GWAS summary slices and two profiles were checked independently for allele orientation, Wald probabilities, frequencies, exclusions and SE-N coordinates.",
        current_qualification=QUAL,current_documentation="docs/"+GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
        source_role_qualification=SOURCE,new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0)
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:continue
        r=group[p["paper_id"]];a=r["primary"]
        u=next(x for x in p["tools"] if x["tool_id"]=="easyqc")
        fields=dict(analysis_role="GWAS summary-statistic quality control and allele harmonization",use_summary=r["use_summary"],
            implementation_scope_note=r["scope"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
            evidence_paragraph_sha256=a["paragraph_sha256"],matched_text=a["matched_text"],
            evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
            source_role_qualification=dict(record=SOURCE,reported_edition=r["version"],attribution="study methods"))
        u.update(fields,version_reported_near_name=r["version"],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
        key=(p["pmcid"],"easyqc")
        if key in reviews: reviews[key].update(fields)
        else:ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="easyqc",**fields))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,easyqc_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=242,upstream=196,including_existing_adapters=242+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts="250 papers · 242 validated tool families (46 native, 196 upstream) · 2,495 reviewed uses · 300 pending uses · 211 missing labels"
    notice=("GWAS variant filters and cohort diagnostics",counts,NOTE,ACTION,GUIDE,"easyqc-notice","umi-tools-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,group)],None,notice))
    sums=checksums(before[SUMS])
    for n,b in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(b).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(h+"  "+n+eol for n,h in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    args=p.parse_args();require(not args.apply or args.xml_cache,"Applying the review requires the frozen full texts")
    before,after=transition(args.xml_cache);update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
