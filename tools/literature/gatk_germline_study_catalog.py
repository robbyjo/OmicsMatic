"""Review GATK attribution and qualify historical germline recalibration and joint genotyping."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import bowtie2_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "cf55add960fd0ae17aa54ec10f43c47f6d03031a"
DIR = "docs/literature/gatk-germline-studies/"
QUAL, REGISTRY, SOURCE = (DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/GatkToolsCli.java"
GUIDE = "gatk-germline-studies.md"
NOTE = "GATK supports historical HaplotypeCaller, BQSR training and application, GenomicsDB import and joint genotyping with sample and reference verification."
ACTION = "Match the GATK edition, JVM, known sites and input annotations to the cohort. Older RAW_MQ data require an explicit compatibility decision. Study-specific VQSR, CNV and legacy operations remain open."
PAPERS = read(ROOT/"tools/literature/gatk_germline_studies/study_roles.json")

def totals():
    return dict(prior.totals(), reviewed_uses=2575,pending_uses=220,scoped_families=243,upstream=197,missing_labels=210)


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
            m=re.search(r"\bgatk(?:[234](?:\.\d+)*)?\b|\bgenome analysis toolkit\b",row["match_text"],re.I)
            if not m:continue
            pid=p["paper_id"]
            anchor=dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=m[0],
                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            anchors.append(anchor)
        if anchors:
            pid=p["paper_id"]
            role=PAPERS[pid]
            require([a["paragraph_index"] for a in anchors]==role["paragraphs"],"GATK contexts changed for "+pid)
            groups[pid]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],
                             primary=next(a for a in anchors if a["paragraph_index"]==role["primary"]),
                             paragraphs=anchors,use_summary=role["use"],scope=role["scope"],version=role["version"],role=role["role"])
    require(groups.keys()==PAPERS.keys() and len(groups)==30,"GATK study census differs")
    return dict(checked_papers=len(papers), roles={"gatk":groups})


def transition(cache=None):
    previous_guide=DATA+"/GATK_WORKFLOWS.md"
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY,previous_guide]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    q=read(ROOT/QUAL)
    require(set(q["releases"])=={"4.0.12.0","4.1.9.0","4.2.2.0","4.7.0.0"},"Qualified GATK editions differ")
    for version,run in q["releases"].items():
        require(run["samples"]==["NA12878","NA12891","NA12892"] and run["relocated_workspace"],"Cohort identity differs")
        require(all(run[k] for k in ("training_tables_exact","bam_records_exact","joint_records_exact","caller_records_exact","hard_filter_records_exact")),"Upstream comparison missing")
        require(run["quality_changed_reads"]>0 and run["bqsr_substitution_observations"]>0 and run["direct_joint_rows"]>0,"Empty recalibration or genotype comparison")
    require(q["releases"]["4.1.9.0"]["failure_controls"]=={"duplicate_gvcf":2,"changed_workspace":2,"wrong_edition":3,"legacy_mq_without_opt_in":2},"Controls differ")
    ref=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(ref["full_generation_readback"] and len(ref["files"])==6 and ref["generation"],"Public source verification missing")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Qualified file changed: "+n)
    group=source["roles"]["gatk"]
    tool=next(t for t in tools if t["id"]=="gatk")
    require(set(tool["papers"])==group.keys() and tool["implementation_status"]=="upstream-adapter-validated","Prior GATK coverage changed")
    provider=next(t for t in registry if t["id"]=="gatk")
    historical_scope=tool["implementation_scope"]
    historical_source=tool["implementation_source"]
    historical_validation=tool["validation_note"]
    provider.update(current_coverage=tool["implementation_status"],coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_scope=NOTE,implementation_source=ENTRY,prior_scope=historical_scope,
                prior_implementation_source=historical_source,prior_validation=historical_validation,
                validation_note="Four official releases compared on publicly available human read and gVCF data. Direct runs verify recalibration tables, base qualities, caller records and joint genotypes. The study roles distinguish executable use, callset provenance and alternative engines.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
                source_role_qualification=SOURCE,new_scoped_integration_credit=0,new_upstream_family_credit=0,new_native_family_credit=0)
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:continue
        r=group[p["paper_id"]];a=r["primary"]
        u=next(x for x in p["tools"] if x["tool_id"]=="gatk")
        fields=dict(analysis_role=r["role"],use_summary=r["use_summary"],
            implementation_scope_note=r["scope"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
            evidence_paragraph_sha256=a["paragraph_sha256"],matched_text=a["matched_text"],
            evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
            source_role_qualification=dict(record=SOURCE,reported_edition=r["version"],attribution="study text"))
        u.update(fields,version_reported_near_name=r["version"],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
        key=(p["pmcid"],"gatk")
        if key in reviews: reviews[key].update(fields)
        else:ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="gatk",**fields))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,gatk_germline_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=243,upstream=197,including_existing_adapters=243+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts="250 papers · 243 validated tool families (46 native, 197 upstream) · 2,575 reviewed observations · 220 pending observations · 210 missing labels"
    notice=("GATK germline workflows and attribution across 30 papers",counts,NOTE,ACTION,GUIDE,"gatk-germline-study-notice","bowtie2-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,group)],None,notice))
    after[previous_guide]=("For the current commands, historical editions, base quality recalibration and GenomicsDB workflows, see the [GATK germline study guide](../../gatk-germline-studies.md).\n\n"+before[previous_guide].decode()).encode()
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
