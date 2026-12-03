"""Publish ilastik paper roles, preserving the previous qualified population."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import subread_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
read,encode=prior.read,prior.encode
BASE="7051284049cb93fa0821375a3113b3bd598b6a7a"
DIR="docs/literature/ilastik/"
QUAL,REGISTRY,SOURCE=[DIR+s+".json" for s in ("QUALIFICATION","REGISTRY","SOURCE-ROLES")]
ENTRY="src/main/java/org/jlinalg/cli/IlastikCli.java"
NOTE="Run the original ilastik 1.4.0 pixel classifier on supplied images, export class probabilities or labels and refit annotated projects. Java computes directed colocalization on paired registered label masks."
ACTION="Read WARNINGS.md. Supply a matching trained pixel classifier and correctly ordered channels. Retraining requires the original annotated project and training images. Supply masks on the same grid for conditional colocalization."
STUDIES={
    "P026":(None,"Microscopy focus and cell-area detection","The authors used ilastik for detecting microscopy foci and segmenting cell areas in time-lapse images.","Software attribution only. The study's microscopy analysis was not rerun."),
    "P040":("1.4.0","Supervised pixel classification of IMC images","The authors trained ilastik with annotated image crops to classify nucleus, cytoplasm and background. CellProfiler subsequently used the pixel classifications to construct cell masks and extract intensities.","The upstream reference pipeline supplies an independent trained model and original example images. The study's own CellProfiler projects document the surrounding processing. Its patient-specific ilastik model was not identified in the released files."),
    "P070":(None,"RNA-ISH pixel classification and conditional colocalization","The authors trained an ilastik pixel classifier to identify expressed genes on RNA-ISH images. They counted dual-positive pixels and divided by the number positive for the conditioning gene.","Prediction requires a supplied project. Native Java calculates the reported directed statistic on registered label masks. The paper gives rounded pixel totals. Its original fitted project and paired RNA-ISH masks were not identified in the checked deposits.")
}

def totals():
    return dict(prior.totals(),scoped_families=223,upstream=181,reviewed_uses=2392,pending_uses=393,missing_labels=223)


def census(papers,cache):
    out={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==p["xml_sha256"],"Full text changed")
        xml=ET.fromstring(raw)
        require(p["doi"].lower() in [(e.text or "").lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type")=="doi"],"DOI changed")
        anchors=[]
        for row in paragraphs(xml):
            match=re.search(r"(?<![A-Za-z])ilastik(?![A-Za-z])",row["text"],re.I)
            if match:
                anchors.append(dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=match[0],
                                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid=p["paper_id"]
        edition,role,use,scope=STUDIES[pid]
        prev=next(t for t in p["tools"] if t["tool_id"]=="ilastik")
        a=next(a for a in anchors if a["paragraph_sha256"]==prev["evidence_paragraph_sha256"])
        out[pid]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],edition=edition,role=role,use_summary=use,
                     scope=scope,primary=a,paragraphs=anchors)
    require(out.keys()==STUDIES.keys(),"Source population differs")
    return dict(checked_papers=len(papers),named_papers=len(out),papers=out)


def transition(cache=None):
    q=read(ROOT/QUAL)
    require(q["passed_package_checks"] and q["retrieved_references"]==len(read(ROOT/DIR/"REFERENCE-GCS.json")),"Missing packaged or reference qualification")
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(len(refs)==8 and all(x["full_generation_readback"] and x["generation"] and x["bytes"]>0 and x["crc32c"] for x in refs.values()),"Reference recovery incomplete")
    require(q["path_controls"]["mapped_lanes"]==14 and q["path_controls"]["crop"]["values"]==250000 and q["path_controls"]["crop"]["different"]==0 and q["path_controls"]["missing_runtime_exit"]==3 and q["path_controls"]["missing_training_images_exit"]==2,"Moved or missing input handling differs")
    c=q["comparison"]
    require(c["imc_direct"]["values"]==4320000 and c["imc_direct"]["different"]==0 and c["imc_float_direct"]["maximum"]<=1e-6,"Original predictions differ")
    require(c["imc_deposited"]["values"]==4320000 and "argmax_label_disagreements" in c["imc_deposited"],"Original tissue probability map missing")
    require(c["retrained_labels"]["values"]==1440000 and c["retrained_labels"]["different"]==0 and c["training_lanes"]==14,"Saved retraining result unverified")
    require(c["legacy_0_6_project"]["original_failed"] and c["legacy_0_6_project"]["packaged_exit"]==2 and c["legacy_0_6_project"]["successful_outputs"]==0,"Legacy failure not retained")
    require(c["native_mask_counts"]==dict(pixels=1376256,given_positive=37744,target_positive=38647,dual_positive=32999),"Native mask comparison changed")
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0) and q["installer_exit_controls"]==dict(permission=3,checksum=2),"Admission checks changed")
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
        use=next(t for t in paper["tools"] if t["tool_id"]=="ilastik")
        require(use["evidence_paragraph_sha256"]==r["primary"]["paragraph_sha256"],"Primary anchor differs")
        review=next((t for t in ledger["reviews"] if t["pmcid"]==paper["pmcid"] and t["tool_id"]=="ilastik"),None)
        if review is None:
            review=dict(tool_id="ilastik",doi=paper["doi"],pmcid=paper["pmcid"])
            ledger["reviews"].append(review)
        for row in (use,review):
            row.update(analysis_role=r["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
        use.update(review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open")
    tool=next(t for t in tools if t["id"]=="ilastik")
    provider=next(t for t in registry if t["id"]=="ilastik")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(),"Unexpected prior ilastik status")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,implementation_scope=NOTE,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={pid:r["scope"] for pid,r in roles.items()},
                validation_note="Original ilastik runtime and public microscopy projects. See qualification for prediction, retraining and mask comparisons.")
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,ilastik_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=181,scoped=223,including_existing_adapters=223+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated counts differ")
    after={k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    notice=("ilastik microscopy pixel classification and colocalization","250 papers · 223 validated tool families (42 native, 181 upstream) · 2,392 reviewed uses · 393 pending uses · 223 missing labels",NOTE,ACTION,"ilastik.md","ilastik-notice","subread-counts-notice")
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
