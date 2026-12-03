"""Publish the three Locityper study roles and verified runtime coverage."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import ilastik_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
read,encode=prior.read,prior.encode
BASE="0899ce21bfc91d29c6537bbc54c17b2faeac0009"
DIR="docs/literature/locityper/"
QUAL,REGISTRY,SOURCE=[DIR+s+".json" for s in ("QUALIFICATION","REGISTRY","SOURCE-ROLES")]
ENTRY="src/main/java/org/jlinalg/cli/LocityperCli.java"
NOTE="Original Locityper 0.18.0 indexed-BAM genotyping and panel alignment, original 0.10.9 paired-FASTQ genotyping, and native Java diploid trio concordance using panel edit distances."
ACTION="Use a matching edition, locus panel and sample background. Inspect WARNINGS.md for missing dependencies, discarded reads or incomplete trios. Restore the pinned inputs before repeating the TNNT1 comparison."
STUDIES={
    "P235":("0.10.9","MUC5AC and MUC5B haplotype genotyping","The authors built CHM13 mucin panels from 99 diploid genomes, assessed leave-one-out predictions and genotyped short-read cohorts using Locityper 0.10.9. They compared haplogroup calls with tagging variants.","The historical paired-read genotyper was exercised on public human TNNT1 data. The original 198-haplotype mucin panel, high-accuracy WFA panel construction and controlled All of Us analyses remain outside the validation."),
    "P247":("0.18.0","Targeted haplotype genotyping and validation","The authors constructed panels for complex loci, recruited reads, estimated diploid genotypes, compared full and leave-one-out reference panels and measured family transmission by sequence edit distance. The methods report 0.18.0. The released 3,202-sample Illumina calls and trio data are labelled 0.17.3.","For TNNT1 the wrapped 0.18.0 genotyper matched the deposited HG00096 call. All 1,806 Java trio output rows were checked against the original calculation and the deposit. Other loci, technologies and study-wide performance measures remain open."),
    "P249":(None,"Published leave-one-out benchmark and unmasked haplotype alignment","The authors compared ctyper with Locityper on HLA and challenging medically relevant loci and used the alignment method distributed with Locityper for unmasked sequences. Their comparison code reads the released leave-one-out Illumina QV table.","The 0.18.0 pairwise alignment workflow was tested on an unmasked human panel. The paper does not specify the Locityper edition or complete alignment command. Reproducing the ctyper benchmark and its masked-sequence alignments remains open.")
}

def totals():
    return dict(prior.totals(),scoped_families=224,upstream=182,reviewed_uses=2395,pending_uses=390,missing_labels=222)


def census(papers,cache):
    out={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"],"Full text changed")
        xml=ET.fromstring(raw)
        require(p["doi"].lower() in [(e.text or "").lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type")=="doi"],"DOI changed")
        anchors=[]
        for row in paragraphs(xml):
            match=re.search(r"(?<![A-Za-z])locityper(?![A-Za-z])",row["text"],re.I)
            if match:
                anchors.append(dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=match[0],
                                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid=p["paper_id"]
        edition,role,use,scope=STUDIES[pid]
        prev=next(t for t in p["tools"] if t["tool_id"]=="locityper")
        a=next(a for a in anchors if a["paragraph_sha256"]==prev["evidence_paragraph_sha256"])
        out[pid]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],edition=edition,role=role,use_summary=use,
                     scope=scope,primary=a,paragraphs=anchors)
    require(out.keys()==STUDIES.keys(),"Source population differs")
    return dict(checked_papers=len(papers),named_papers=len(out),papers=out)


def transition(cache=None):
    q=read(ROOT/QUAL)
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    c=q["comparison"]
    require(len(refs)==12 and all(x["full_generation_readback"] and x["bytes"] and x["crc32c"] for x in refs.values()),"Incomplete reference recovery")
    require(c["trio_rows"]==1806 and c["upstream_trio_exact"] and c["deposited_trio_exact"] and c["paf_rows"]==3655 and c["paf_exact_rows"],"Panel or trio benchmark differs")
    require(set(c["editions"])=={"0.10.9","0.18.0"} and all(x["original_result_equal"] and x["genotype"]==c["deposited"]["genotype"] for x in c["editions"].values()),"Direct or deposited genotype check failed")
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0) and q["controls"]=={"runtime_skip":3,"missing_pair":2,"permission_skip":3,"wrong_edition":3},"Negative control failure")
    for name,sha in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sha,"Qualification source changed: "+name)
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior population changed")
    source=census(papers,cache) if cache else read(ROOT/SOURCE)
    roles=source["papers"]
    for paper in papers:
        r=roles.get(paper["paper_id"])
        if not r:continue
        use=next(t for t in paper["tools"] if t["tool_id"]=="locityper")
        require(use["evidence_paragraph_sha256"]==r["primary"]["paragraph_sha256"],"Primary anchor differs")
        review=next((t for t in ledger["reviews"] if t["pmcid"]==paper["pmcid"] and t["tool_id"]=="locityper"),None)
        if review is None:
            review=dict(tool_id="locityper",doi=paper["doi"],pmcid=paper["pmcid"])
            ledger["reviews"].append(review)
        for row in (use,review):
            row.update(analysis_role=r["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
        use.update(review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open")
    tool=next(t for t in tools if t["id"]=="locityper")
    provider=next(t for t in registry if t["id"]=="locityper")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(),"Unexpected prior locityper status")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,implementation_scope=NOTE,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={pid:r["scope"] for pid,r in roles.items()},
                validation_note="Public TNNT1 genotype, complete pairwise panel alignments and IGSR pedigree comparisons. See qualification for editions and differences.")
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,locityper_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=182,scoped=224,including_existing_adapters=224+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated counts differ")
    after={k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    notice=("Locityper haplotype genotyping and trio concordance","250 papers · 224 validated tool families (42 native, 182 upstream) · 2,395 reviewed uses · 390 pending uses · 222 missing labels",NOTE,ACTION,"locityper.md","locityper-notice","ilastik-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,notice))
    sums=checksums(before[SUMS])
    for name,content in after.items():
        if name.startswith(DATA+"/"):sums[Path(name).name]=hashlib.sha256(content).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true");a=p.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires the frozen article XML")
    before,after=transition(a.xml_cache);update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
