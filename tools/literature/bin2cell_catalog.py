"""Update the two bin2cell paper roles against the qualified StarDist catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import stardist_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views,require,update_outputs
ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
read,encode=prior.read,prior.encode
BASE="48c62f1e108b134e1a9743c1af6f6094a5472805"
DIR="docs/literature/bin2cell/"
QUAL,REGISTRY,SOURCE=[DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES")]
ENTRY="src/main/java/org/jlinalg/cli/Bin2CellCli.java"
NOTE="bin2cell 0.3.2 reconstructs lung cells using H&E and expression masks, volume-ratio expansion and secondary rescue. The 0.3.0 adrenal workflow supplies expanded labels to Java aggregation of the original raw UMIs and mean coordinates per sample."
ACTION="Read WARNINGS.md. The lung profile sums destriped expression. For adrenal data, supply the original sample/barcode/x/y map and raw counts. Check any sample_Cell_NA groups before interpretation. Supplied masks must match the generated image frame."
NOTICE="250 papers · 221 validated tool families (42 native, 179 upstream) · 2,385 reviewed uses · 397 pending uses · 226 missing labels"
USE={
"P051":"Reconstructed Visium HD lung cells with bin2cell 0.3.2. The study destriped the counts, expanded H&E nuclei by volume ratio, recovered additional cells from a smoothed expression image, then combined bins by joint label.",
"P117":"Expanded nuclei on both adrenal slides with bin2cell 0.3.0. The accompanying R notebook joined the expanded labels by barcode and sample, summed the original Spatial.002um counts by cell and averaged the original x and y coordinates."}
SCOPES={
"P051":"The original 0.3.2 spatial workflow was compared on a registered patch of the published TMA9 slide. The expression grid uses adjusted bin totals. Per-gene detection counts and whole-slide H&E geometry were checked against the released cell object. Polygon visualization and complete cell-by-cell cohort reproduction remain open.",
"P117":"Both deposited slides contributed registered count and image patches. Bin labels and destriped counts were compared with 0.3.0. Native raw-count sums and mean coordinates were compared with the released R operations, including its handling of missing label joins. Repeating the full study requires the original sample regions and coordinates."}
def totals():return dict(prior.totals(),scoped_families=221,upstream=179,missing_labels=226)
def transition():
    q=read(ROOT/QUAL)
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0),"Java tests differ")
    for case in ("male","female","lung"):
        c=q["direct"][case]
        require(c["bins_compared"]>1000 and c["label_mismatches"]==0 and c["destriped_bins"]["max_absolute_difference"]<1e-8,"Missing bin comparison "+case)
    for case in ("male","female"):
        c=q["raw_counts"][case]
        require(c["features"]==32285 and c["nonzero"]>200000 and c["count_difference"]==0 and c["centroid_difference"]<1e-7,"Missing original count comparison")
    whole=q["whole_slide"]
    require(q["direct"]["lung"]["rescued_cells"]>0 and whole["whole_equal_gene_detection_counts"]==17252 and whole["whole_compared_rgb_pixels"]==238906984 and whole["whole_different_rgb_pixels"]==0,"Missing TMA9 evidence")
    require(q["missing_runtime_exit"]==3 and q["invalid_mask_exit"]==2,"Missing runtime/input status checks")
    for name,sha in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sha,"Validated source differs: "+name)
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")["files"]
    require(len(refs)==9 and all(v["full_generation_readback"] for v in refs.values()),"Missing verified GEO objects")
    before={k:subprocess.check_output(["git","cat-file","blob",BASE+":"+k],cwd=ROOT) for k in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous population differs")
    tool=next(t for t in tools if t["id"]=="bin2cell")
    provider=next(t for t in registry if t["id"]==tool["id"])
    require(tool["implementation_status"]=="missing","Previous coverage differs")
    source=read(ROOT/tool["source_role_qualification"])
    roles=source["papers"]
    require(roles.keys()==USE.keys(),"Previous source roles differ")
    source["study_scripts"]=DIR+"STUDY-SOURCES.json"
    provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=NOTE)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,workflow_qualification=QUAL,implementation_scope=NOTE,
                source_role_qualification=SOURCE,paper_role_coverage=SCOPES,validation_note="Three registered study patches, whole-slide input checks and two independent R raw-count comparisons.")
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles:continue
        role=roles[pid]
        role.update(use_summary=USE[pid],scope=SCOPES[pid])
        use=next(t for t in paper["tools"] if t["tool_id"]=="bin2cell")
        review=next(t for t in ledger["reviews"] if t["tool_id"]=="bin2cell" and t["pmcid"]==paper["pmcid"])
        require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==role["primary"]["paragraph_sha256"],"Paper anchor differs")
        for row in (use,review):row.update(use_summary=USE[pid],implementation_scope_note=SCOPES[pid],study_code_evidence=source["study_scripts"])
    star=next(t for t in tools if t["id"]=="stardist")
    star_source=read(ROOT/star["source_role_qualification"])
    star_path=DIR+"STARDIST-SOURCE-ROLES.json"
    star["source_role_qualification"]=star_path
    for pid,scope in {
        "P051":"The two Python models were compared through bin2cell 0.3.2 on a registered patch of the deposited TMA9 lung slide. The separate ImageJ DAPI workflow remains open.",
        "P117":"Both H&E model calls and subsequent bin assignments were compared on registered patches from the two deposited slides. Whole-slide adrenal study reproduction still requires the original sample regions and inputs."
    }.items():
        star_source["papers"][pid]["scope"]=scope
        star["paper_role_coverage"][pid]=scope
        paper=next(x for x in papers if x["paper_id"]==pid)
        use=next(u for u in paper["tools"] if u["tool_id"]=="stardist")
        review=next(u for u in ledger["reviews"] if u["tool_id"]=="stardist" and u["pmcid"]==paper["pmcid"])
        for row in (use,review):row.update(implementation_scope_note=scope,downstream_qualification=QUAL)
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,bin2cell_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(upstream=179,scoped=221,including_existing_adapters=221+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New population differs")
    after={k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    alert=("bin2cell spatial bin assignment and cell counts",NOTICE,NOTE,ACTION,"bin2cell.md","bin2cell-notice","stardist-notice")
    after[star_path]=encode(star_source)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles),(star,star_source["papers"])],None,alert))
    sums=checksums(before[SUMS])
    for k,v in after.items():
        if k.startswith(DATA+"/"):sums[Path(k).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--apply",action="store_true");a=p.parse_args()
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
