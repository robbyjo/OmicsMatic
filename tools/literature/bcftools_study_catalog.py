"""Review the complete BCFtools census and qualify historical variant operations."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import rmats_fit_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "78823bc702f3fdc340d58b0cadf1160247bb46a2"
DIR = "docs/literature/bcftools-studies/"
QUAL, REGISTRY, SOURCE = (DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/BcfStudyCli.java"
GUIDE = "bcftools-studies.md"
NOTE = "BCFtools now supports historical cohort merges, quality filters, normalization, ordered haplotype consensus, ROH and gene-level transcript selection in addition to the original hts-tools operations."
ACTION = "Choose the reported version, match the reference build and verify the model, sample order and allele definitions. Inspect no-information ROH samples and consensus skips. Several studies leave the exact command unspecified."
PAPERS = read(ROOT/"tools/literature/bcftools_studies/study_roles.json")

def totals():
    return dict(prior.totals(), reviewed_uses=2523,pending_uses=272,scoped_families=243,upstream=197,missing_labels=210)


def census(papers,cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    groups={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"],"Full-text checksum differs")
        tree=ET.fromstring(raw)
        require(any((x.text or "").lower()==p["doi"].lower() for x in tree.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"),"DOI differs")
        anchors=[]
        for row in paragraphs(tree):
            m=re.search(r"\bbcf[ -]?tools?\b",row["match_text"],re.I)
            if not m:continue
            pid=p["paper_id"]
            anchor=dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=m[0],
                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            anchors.append(anchor)
        if anchors:
            pid=p["paper_id"]
            role=PAPERS[pid]
            require([a["paragraph_index"] for a in anchors]==role["paragraphs"],"BCFtools contexts changed for "+pid)
            groups[pid]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],
                             primary=next(a for a in anchors if a["paragraph_index"]==role["primary"]),
                             paragraphs=anchors,use_summary=role["use"],scope=role["scope"],version=role["version"],role=role["role"])
    require(groups.keys()==PAPERS.keys() and len(groups)==27,"BCFtools study census differs")
    ref=read(ROOT/DIR/"REFERENCE-GCS.json")
    return dict(checked_papers=len(papers),roles={"bcftools":groups},supplements={
        "P159":dict(file="P159-supplement.pdf",sha256=ref["files"]["P159-supplement.pdf"]["sha256"],pages=[3,7],
                    roles="ROH inputs, within-cohort ancestry group analysis, four LD cutoffs and a Phred cutoff of 20. QC used 1.16. csq was used with canonical GENCODE 43 transcripts."),
        "P214":dict(file="P214-tables.xlsx",sha256=ref["files"]["P214-tables.xlsx"]["sha256"],source="Table S5",
                    roles="BCFtools 1.14 roh with one thread and AF-dflt 0.4. Also norm with multiallelic splitting followed by sort, and csq during annotation.")})


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    q=read(ROOT/QUAL)
    ops=q["operations"]
    require(q["tests"]==4 and q["jar_sha256_verified"] and q["raw_panel_records"]==38083,"Packaged validation missing")
    require(q["controls"]=={"repeated_cohort":2,"unphased_heterozygote":2} and ops["merge-1.9-exact-shared"]["variants"]==133,"Merge controls changed")
    require(ops["roh-1.11"]==dict(state_rows=150724,regions_selected=16,direct_records_exact=True) and ops["roh-1.14"]["direct_records_exact"],"ROH differs")
    require(ops["negative-strand"]["reverse_complement_exact"] and ops["tetraploid"]["source_genotypes_exact"] and ops["split-vep"]["gene_level_priority_exact"],"Study comparisons changed")
    ref=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(ref["full_generation_readback"] and len(ref["files"])==5 and ref["generation"],"Reference readback missing")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Qualified file changed: "+n)
    group=source["roles"]["bcftools"]
    tool=next(t for t in tools if t["id"]=="bcftools")
    require(set(tool["papers"])==group.keys() and tool["implementation_status"]=="upstream-adapter-validated","Prior BCFtools coverage changed")
    provider=next(t for t in registry if t["id"]=="bcftools")
    historical_scope=tool["implementation_scope"]
    historical_source=tool["implementation_source"]
    historical_validation=tool["validation_note"]
    provider.update(current_coverage=tool["implementation_status"],coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_scope=NOTE,implementation_source=ENTRY,prior_scope=historical_scope,
                prior_implementation_source=historical_source,prior_validation=historical_validation,
                validation_note="Nine historical releases, independent genotype and sequence checks, direct ROH comparison, strict INFO cutoffs, allele normalization and gene-level transcript priority.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
                source_role_qualification=SOURCE,new_scoped_integration_credit=0,new_upstream_family_credit=0,new_native_family_credit=0)
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:continue
        r=group[p["paper_id"]];a=r["primary"]
        u=next(x for x in p["tools"] if x["tool_id"]=="bcftools")
        fields=dict(analysis_role=r["role"],use_summary=r["use_summary"],
            implementation_scope_note=r["scope"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
            evidence_paragraph_sha256=a["paragraph_sha256"],matched_text=a["matched_text"],
            evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
            source_role_qualification=dict(record=SOURCE,reported_edition=r["version"],attribution="study text and named supplementary evidence" if p["paper_id"] in source["supplements"] else "study text"))
        u.update(fields,version_reported_near_name=r["version"],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
        key=(p["pmcid"],"bcftools")
        if key in reviews: reviews[key].update(fields)
        else:ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="bcftools",**fields))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,bcftools_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=243,upstream=197,including_existing_adapters=243+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts="250 papers · 243 validated tool families (46 native, 197 upstream) · 2,523 reviewed observations · 272 pending observations · 210 missing labels"
    notice=("Historical BCFtools workflows across 27 papers",counts,NOTE,ACTION,GUIDE,"bcftools-study-notice","rmats-fit-notice")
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
