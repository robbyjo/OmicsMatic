"""Rebuild or verify the scArches addition to the frozen 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import depict_catalog as prev
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from scarches.source_roles import collect

ROOT, META, DATA = prev.ROOT, prev.META, prev.DATA
FOLDER = "docs/literature/scarches-transfer"
SOURCE, REGISTRY, QUAL = [FOLDER+"/"+name+".json" for name in ("SOURCE-ROLES","REGISTRY","QUALIFICATION")]
COVERAGE = DATA+"/scarches-transfer-coverage.json"
SUMS = prev.previous.SUMS
ENTRY = "src/main/java/org/jlinalg/cli/ScarchesTransferCli.java"
NOTE = "Native Java computes scArches weighted labels and Euclidean uncertainty on shared latent coordinates. The paper census distinguishes ArchMap uncertainty from scANVI model predictions and popV online mapping."
ACTION = "Supply reference and query coordinates from the same fitted latent space. Check WARNINGS.md for boundary ties and undefined votes. Use the appropriate atlas classifier for model-based predictions."
COUNTS = "250 papers · 212 validated tool families (39 native, 173 upstream) · 2,109 reviewed uses · 642 pending uses · 225 missing labels"
GUIDE = "https://github.com/robbyjo/OmicsMatic/blob/main/docs/scarches-transfer.md"
BASE = "d53666890c85934391a2fb36b2b15ebe4fdf8bd4"


def totals():
    return dict(prev.totals(),scoped_families=212,native=39,reviewed_uses=2109,pending_uses=642,missing_labels=225)


def sources(root):
    source = prev.read(root/SOURCE)
    q = prev.read(root/QUAL)
    reference = prev.read(root/FOLDER/"REFERENCE-GCS.json")
    prev.require(reference["full_generation_readback"] and q["dataset_sha256"]==reference["sha256"],"PBMC reference changed")
    for k,row in zip((15,50),q["runs"],strict=True):
        prev.require(row["k"]==k and row["neighbor_ids_and_ranks_matched"]==140*k and row["annotation_calls_matched"]==420 and
                     row["max_uncertainty_error"]<1e-12 and row["max_distance_error"]<1e-12,"Incomplete source comparison")
    prev.require(q["focused_java_tests"]==3 and q["reference_cells"]==560 and q["query_cells"]==140 and q["latent_axes"]==50,"Incomplete control")
    for path,sha in q["source_sha256_lf"].items():
        prev.require(hashlib.sha256((root/path).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sha,"Changed source: "+path)
    prev.require(source["papers_checked"]==250 and source["named_paragraphs"]==8 and set(source["papers"])=={"P083","P085","P093"},"Incomplete source review")
    return source


def transition(root):
    source = sources(root)
    # The older verifier pins the shared dispatcher. Read the published base
    # directly, then check that only the new route and its help line were added.
    def original(name):
        return subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=root)
    dispatcher="src/main/java/org/jlinalg/cli/JLinAlgCli.java"
    lines=(root/dispatcher).read_bytes().replace(b"\r\n",b"\n").splitlines(keepends=True)
    additions=[l for l in lines if b"scarches-transfer" in l or b"return ScarchesTransferCli.run(" in l]
    prev.require(len(additions)==3 and b"".join(l for l in lines if l not in additions)==original(dispatcher).replace(b"\r\n",b"\n"),
                 "Review changes to the shared CLI dispatcher")
    before={n:original(n) for n in [*META,SUMS,prev.REGISTRY]}
    prev.require(len(checksums(before[SUMS]))==1018 and prev.qualified(root)==prev.read(root/prev.SOURCE),"Predecessor qualification changed")
    registry = json.loads(before[prev.REGISTRY])
    papers,inventory,summary,ledger = [json.loads(before[META[i]]) for i in (0,1,2,7)]
    prev.require(validate(papers,inventory,summary,ledger,registry)==prev.totals(),"Invalid preceding catalog")
    records = source["papers"]
    scopes = {pid:r["remaining_scope"] for pid,r in records.items()}
    roles = {}
    for paper in papers:
        pid = paper["paper_id"]
        uses = [u for u in paper["tools"] if u["tool_id"]=="scarches"]
        prev.require(len(uses)==int(pid in records),"Changed scArches membership: "+pid)
        if not uses: continue
        use,rec = uses[0],records[pid]
        idx = use["evidence_paragraph_index"]
        prev.require(rec["xml_sha256"]==paper["xml_sha256"] and rec["paragraphs"][str(idx)]["sha256"]==use["evidence_paragraph_sha256"],"Invalid source anchor: "+pid)
        supporting = [dict(paragraph_index=int(i),section=row["section"],paragraph_sha256=row["sha256"])
                      for i,row in rec["paragraphs"].items() if int(i)!=idx]
        review = dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id="scarches",evidence_paragraph_sha256=use["evidence_paragraph_sha256"],
                      use_summary=rec["use_summary"],implementation_scope_note=scopes[pid],supporting_evidence=supporting)
        ledger["reviews"].append(review)
        roles[pid] = dict(operation=rec["role"],reported_edition=rec["edition"],remaining_scope=scopes[pid],
                          native_vote_control_applies=pid=="P083",author_cohort_reproduced=False)
        use.update(use_summary=rec["use_summary"],implementation_scope_note=scopes[pid],supporting_evidence=supporting,
                   source_role_qualification=roles[pid],review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census")
    defn = next(t for t in registry if t["id"]=="scarches")
    tool = next(t for t in inventory if t["id"]=="scarches")
    prev.require(defn["current_coverage"]==tool["implementation_status"]=="missing","Unexpected previous scArches status")
    defn.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(defn,implementation_status=defn["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note="The packaged command matched all 840 annotation calls and 9,100 neighbor identities in two PBMC runs.",
                workflow_qualification=QUAL,source_review_qualification=SOURCE,paper_role_coverage=scopes,paper_role_qualification=roles)
    summary.update(current_effective_registry=REGISTRY,scarches_transfer_qualification=QUAL,reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in inventory)))
    for key in ("scoped","native","including_existing_adapters"): summary["integration_family_counts"][key]+=1
    prev.require(validate(papers,inventory,summary,ledger,registry)==totals(),"Invalid new catalog totals")
    after = {META[i]:prev.encoded(obj) for i,obj in ((0,papers),(1,inventory),(2,summary),(7,ledger))}
    prev.require(after[META[7]].startswith(before[META[7]].removesuffix(b"\n  ]\n}\n")+b","),"Previous reviews changed")
    after[REGISTRY]=prev.encoded(registry)
    after[COVERAGE]=prev.encoded(dict(roles=roles,qualification=QUAL,source_review=SOURCE,native_families_added=1,totals=totals(),warnings=ACTION))
    notice = f"# scArches label transfer\n\n{COUNTS}.\n\n{NOTE}\n\n**Warnings and required actions**\n\n{ACTION}\n\n[Command and paper roles](../../scarches-transfer.md)\n\n---\n\n"
    for name in META[3:7]: after[name]=notice.encode()+before[name]
    aside = f'<aside id="scarches-notice" class="azimuth-current-notice"><h2>scArches label transfer</h2><p>{COUNTS}</p><p>{NOTE}</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>{ACTION}</p></div><a href="{GUIDE}">Command and paper roles</a></aside>'
    for name in META[8:]:
        page=before[name].decode()
        if name==META[8]:
            payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page,count=re.subn(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',lambda m:m[1]+payload+m[3],page,count=1,flags=re.S)
            prev.require(count==1 and page.count("t.tool_id==='depict'?esc(t.tool)")==1,"Missing paper browser renderer")
            page=page.replace("t.tool_id==='depict'?esc(t.tool)","['scarches','depict'].includes(t.tool_id)?esc(t.tool)")
            page=page.replace("['sbayesr','depict'].includes(t.tool_id)","['sbayesr','depict','scarches'].includes(t.tool_id)")
        head,body=page.split("<body>",1)
        marker='<site-header root="./"></site-header>'
        prev.require(body.startswith('<aside id="depict-notice"') and body.count(marker)==1,"Unexpected browser layout")
        older,content=body.split(marker,1)
        after[name]=(head+"<body>"+aside+'<details id="scarches-history"><summary>Earlier catalog notices</summary>'+older+"</details>"+marker+content).encode()
    sums=checksums(before[SUMS])
    for name,raw in after.items():
        if name.startswith(DATA+"/"): sums[Path(name).name]=hashlib.sha256(raw).hexdigest()
    newline="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+newline for n,v in sorted(sums.items())).encode()
    prev.require(len(sums)==1019,"Checksum population changed")
    return before,after


def run(root,cache,apply):
    if cache:
        prev.require(collect(cache)==prev.read(root/SOURCE),"Frozen article replay differs")
    elif apply: raise ValueError("Supply --xml-cache to update the catalog")
    before,after=transition(root)
    if apply:
        for name,raw in after.items():
            p=root/name
            prev.require((p.read_bytes() if p.exists() else None) in (raw,before.get(name)),"Concurrent edit: "+name)
        unchanged={n:d for n,d in checksums(before[SUMS]).items() if DATA+"/"+n not in after}
        verify_sums(root,unchanged)
        for name,raw in after.items():
            p=root/name
            old=p.read_bytes() if p.exists() else None
            if old==raw: continue
            prev.require(old==before.get(name),"Concurrent change: "+name)
            with TemporaryDirectory(dir=p.parent) as d:
                temp=Path(d)/"candidate";temp.write_bytes(raw);os.replace(temp,p)
    prev.require(all((root/n).read_bytes()==b for n,b in after.items()),"Catalog differs from the qualified update")
    verify_sums(root,checksums(after[SUMS]))
    return totals()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--apply",action="store_true")
    p.add_argument("--xml-cache",type=Path)
    args=p.parse_args()
    print(json.dumps(run(ROOT,args.xml_cache,args.apply),indent=2))
