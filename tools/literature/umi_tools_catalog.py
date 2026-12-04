"""Publish the two UMI-tools study uses and distinguish the separate STARsolo option."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import fastqc_release_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "f2caac2edfa7aafcf7abcf274d704c3441d4d31d"
DIR = "docs/literature/umi-tools/"
QUAL, REGISTRY, SOURCE = (DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/UmiToolsCli.java"
GUIDE = "umi-tools.md"
NOTE = "Original UMI-tools 1.0.1 BAM deduplication and gene/cell counting, plus pooled barcode grouping by the original networks and native Java connected components."
ACTION = "Use the UMI source and pair policies appropriate for the library. Inspect missing tags and both mate counts. The lineage paper reports at most three mismatches and leaves the network rule unspecified."
PAPERS = {
    "P032":(40,"1.0.1","Counted UMIs and removed duplicate alignments in bulk human RNA-seq with UMI-tools 1.0.1. The authors then used featureCounts for gene expression.",
            "Original BAM deduplication and UMI counting were compared against direct execution. The RNA-seq paper omits the UMI storage, network and paired-read settings. Its cohort count matrix has not been reproduced."),
    "P134":(47,None,"Collapsed similar lineage barcodes in the pooled libraries across time points and cell lines, allowing at most three mismatches. The reference barcode list supported assignment of cells to lineages.",
            "Native and original clustering are qualified on counted barcodes. Neither the article nor its supplementary methods identify the network rule or tie policy. The study's original pooled UMI-BC frequencies and assignments remain unverified.")
}

def totals():
    return dict(prior.totals(), reviewed_uses=2494,pending_uses=301,scoped_families=241,upstream=195,missing_labels=212)


def census(papers,cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    groups={}; exclusions={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"],"Full-text checksum differs")
        tree=ET.fromstring(raw)
        require(any((x.text or "").lower()==p["doi"].lower() for x in tree.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"),"DOI differs")
        for row in paragraphs(tree):
            m=re.search(r"umi[ _-]?tools?\b",row["match_text"],re.I)
            if not m:continue
            pid=p["paper_id"]
            anchor=dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=m[0],
                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            source=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=anchor)
            if pid=="P073":
                require(row["paragraph_index"]==36 and "1MM_Directional_UMItools" in row["match_text"],"STARsolo option changed")
                exclusions[pid]=dict(source,reason="STARsolo deduplication setting. The study did not attribute this operation to the UMI-tools executable.")
            else:
                index,version,use,scope=PAPERS[pid]
                require(pid not in groups and index==row["paragraph_index"],"Additional UMI-tools context in "+pid)
                groups[pid]=dict(source,use_summary=use,scope=scope,version=version)
    require(groups.keys()==PAPERS.keys() and set(exclusions)=={"P073"},"Census differs")
    return dict(checked_papers=len(papers),roles={"umi-tools":groups},excluded_label_matches=exclusions,
        supplementary_evidence={"P134":dict(page=12,file="lineage-methods.pdf",sha256=read(ROOT/DIR/"REFERENCE-GCS.json")["files"]["lineage-methods.pdf"]["sha256"],
            interpretation="Supplementary Methods repeat the pooled UMI-BC grouping and mismatch threshold. The network algorithm is unspecified.")})


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    q=read(ROOT/QUAL)
    require(len(q["alignments"])==6 and all(r["direct_records_exact"] for r in q["alignments"].values()),"BAM/count controls missing")
    require(all(q["alignments"][k]["source_table_exact"] for k in ("gene","cell")),"Authors' counts differ")
    require(q["alignments"]["single"]["records_or_count_rows"]==728 and len(q["collapse"])==12 and all(v["partition_and_counts_exact"] for v in q["collapse"].values()),"Network comparison missing")
    require(q["failure_controls"]=={"missing":3,"invalid":2,"untagged":2},"Skip or error controls missing")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Qualified file changed: "+n)
    group=source["roles"]["umi-tools"]
    tool=next(t for t in tools if t["id"]=="umi-tools")
    require(set(tool["papers"])==group.keys() and tool["implementation_status"]=="missing","Unexpected prior UMI coverage")
    provider=next(t for t in registry if t["id"]=="umi-tools")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_scope=NOTE,implementation_source=ENTRY,implementation_status=provider["current_coverage"],
        validation_note="Complete direct BAM record and gene or cell count comparisons, plus pooled native and upstream barcode partitions.",
        current_qualification=QUAL,current_documentation="docs/"+GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
        source_role_qualification=SOURCE,new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0)
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:continue
        r=group[p["paper_id"]];a=r["primary"]
        u=next(x for x in p["tools"] if x["tool_id"]=="umi-tools")
        fields=dict(analysis_role="Counting, deduplication and clustering of molecular identifiers",use_summary=r["use_summary"],
            implementation_scope_note=r["scope"],evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
            evidence_paragraph_sha256=a["paragraph_sha256"],matched_text=a["matched_text"],
            evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
            source_role_qualification=dict(record=SOURCE,reported_edition=r["version"],attribution="study methods"))
        u.update(fields,version_reported_near_name=r["version"],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                 evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
        key=(p["pmcid"],"umi-tools")
        if key in reviews: reviews[key].update(fields)
        else:ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="umi-tools",**fields))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,umi_tools_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=241,upstream=195,including_existing_adapters=241+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts="250 papers · 241 validated tool families (46 native, 195 upstream) · 2,494 reviewed uses · 301 pending uses · 212 missing labels"
    notice=("UMI counting and lineage barcode grouping",counts,NOTE,ACTION,GUIDE,"umi-tools-notice","fastqc-versions-notice")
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
