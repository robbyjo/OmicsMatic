"""Publish FastQC assay roles, versions and upstream qualification in the frozen catalog."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import popscle_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "68f56d51760d431a4c34260ef360a5690b4c99b9"
DIR = "docs/literature/fastqc/"
QUAL, REGISTRY, SOURCE = (DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
GUIDE = "fastqc-paper-workflows.md"
NOTE = "Original FastQC per-file reports on FASTQ, SAM and BAM, including mapped-only alignment QC, across five historical releases and 0.13.0. The adapter checks report identities, read counts and module findings."
ACTION = "Select the release and input stage reported for the assay. Mapped-only mode excludes unmapped records and applies upstream soft-clip handling. Inspect WARN and FAIL modules before interpreting library quality."
PATTERN = re.compile(r"(?<![A-Za-z0-9])fast[- ]?qc\b", re.I)


def totals():
    return dict(prior.totals(), reviewed_uses=2493, pending_uses=302)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    curated = read(ROOT/DIR/"PAPER-USES.json")
    groups = {}
    for paper in papers:
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"], "Changed full text "+paper["pmcid"])
        tree = ET.fromstring(raw)
        require(any((x.text or "").lower()==paper["doi"].lower() for x in tree.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"),"Article identity changed")
        for selector in (".//body//table-wrap", ".//body//fig", ".//back//app"):
            require(not any(PATTERN.search(words(x)) for x in tree.findall(selector)), "Additional FastQC context in "+paper["pmcid"])
        hits = []
        for row in paragraphs(tree):
            match = PATTERN.search(row["match_text"])
            if match:
                hits.append(dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=match[0],
                                 paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if hits:
            pid = paper["paper_id"]
            role = curated[pid]
            require([a["paragraph_index"] for a in hits]==role["paragraphs"],"FastQC paragraph list changed in "+pid)
            groups[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],primary=hits[0],
                paragraphs=hits,versions=role["versions"],use_summary=role["use_summary"])
    require(groups.keys()==curated.keys() and len(groups)==24,"FastQC study census changed")
    return dict(checked_papers=len(papers),roles={"fastqc":groups})


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(), "Baseline catalog differs")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    group=source["roles"]["fastqc"]
    q=read(ROOT/QUAL)
    modes={"fastq","sam","sam_mapped","bam","bam_mapped"}
    require(len(q["archive_sha256"])==6 and len(q["comparisons"])==30 and
        {(r["release"],r["format"]) for r in q["comparisons"]}=={(v,m) for v in q["archive_sha256"] for m in modes},"Incomplete comparison matrix")
    require(q["controls"]=={"wrong-release":3,"missing-runtime":3,"no-mapped-records":2,"ambiguous-input":2}, "Failure controls differ")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h, "Qualified source changed: "+n)
    tool=next(t for t in tools if t["id"]=="fastqc")
    require(set(tool["papers"])==group.keys(),"FastQC inventory and methods disagree")
    tool.update(implementation_scope=NOTE,current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE)
    provider=next(t for t in registry if t["id"]=="fastqc")
    provider.update(current_coverage=tool["implementation_status"],coverage_note=NOTE,existing_source=tool["implementation_source"])
    tool.update(provider, public_CLI_available=True, global_CLI_dispatch_available=True,
        validation_note="Six releases matched complete direct FastQC module tables and statuses on the qualified inputs. Original paper-specific QC reports and whole-assay outcomes await comparison.")
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:continue
        r=group[p["paper_id"]];a=r["primary"]
        use=next(u for u in p["tools"] if u["tool_id"]=="fastqc")
        scope = ("The reported release and paper input type are supported." if r["versions"] else
                 "The paper gives no FastQC release. Choose a release explicitly for reanalysis.")
        if p["paper_id"]=="P192":
            scope += " The article does not identify the alignment selection or soft-clip settings."
        fields=dict(implementation_scope_note=scope+" Original study reports were not compared.",analysis_role="Sequencing read quality assessment",use_summary=r["use_summary"],evidence_section=a["section"],
            evidence_paragraph_index=a["paragraph_index"],evidence_paragraph_sha256=a["paragraph_sha256"],matched_text=a["matched_text"],
            supporting_evidence=r["paragraphs"][1:], evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")",
            source_role_qualification=dict(record=SOURCE,reported_editions=r["versions"],attribution="reviewed study methods"))
        use.update(fields,version_reported_near_name=", ".join(r["versions"]) or None,
            review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
            evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
        key=(p["pmcid"],"fastqc")
        if key in reviews:
            reviews[key].update(fields)
        else:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="fastqc",**fields))
    summary.update(current_effective_registry=REGISTRY,fastqc_release_qualification=QUAL,
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    require(validate(papers,tools,summary,ledger,registry)==totals(), "Updated inventory differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts="250 papers · 240 validated tool families (46 native, 194 upstream) · 2,493 reviewed uses · 302 pending uses · 213 missing labels"
    notice=("FastQC versions, raw reads and mapped alignments",counts,NOTE,ACTION,GUIDE,"fastqc-versions-notice","popscle-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,group)],None,notice))
    sums=checksums(before[SUMS])
    for n,b in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(b).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(h+"  "+n+eol for n,h in sorted(sums.items())).encode()
    return before, after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    require(not args.apply or args.xml_cache,"Applying the review requires the frozen full texts")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
