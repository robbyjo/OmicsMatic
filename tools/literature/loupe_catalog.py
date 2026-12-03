"""Publish the classic Visium editor against the previously reviewed Loupe Browser paper uses."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import facsdiva_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs
from visium_matrix.source_roles import collect

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "761df0d901ab2311f99aa1e7d69b3dda86588a0e"
DIR = "docs/literature/loupe-tools/"
REGISTRY, QUAL = DIR+"REGISTRY.json", DIR+"QUALIFICATION.json"
SOURCE = "docs/literature/visium-matrix/LOUPE-BROWSER-SOURCE-ROLES.json"
ENTRY = "src/main/java/org/jlinalg/cli/LoupeToolsCli.java"
GUIDE = "docs/loupe-tools.md"
NOTE = ("Native classic Visium image editor for tissue masks, fiducial refitting and biopsy barcode export. "
        "The browser and Java produced identical region files on three public slides.")
ACTION = ("Inspect the slide overlay and scale. Use the original workflow for HD or dual-image CytAssist registration. "
          "Reproducing the colorectal study assignments requires its original biopsy boundaries or barcode lists.")
SCOPES = {
    "P005": "Classic spot-level tissue annotation is available. The authors’ spinal-cord annotations were unavailable for comparison.",
    "P051": "Classic off-tissue editing is available. The human lung HD registration requires its original workflow.",
    "P085": "Fluorescence-guided tissue selection is available on a registered classic slide. The comparison used an independent cortex slide.",
    "P096": "Classic H&E tissue selection and landmark refitting are available. The historical 4.0 desktop wizard and original study registrations were untested.",
    "P165": "The barcode export was checked on the study’s GSM9066294 image and positions with technical regions. The original 2-mm biopsy assignments remain unavailable."
}


def totals():
    return dict(prior.totals(), native=46, scoped_families=235, missing_labels=214)


def transition(cache=None):
    q = read(ROOT/QUAL)
    require(q["java_tests"]==dict(tests=3, failures=0, errors=0, skipped=0), "Java tests differ")
    require(q["negative_controls"]=={name:2 for name in ["foreign-edits","mismatched-image-coordinates","duplicate-landmark","unsupported-hd","unsupported-cytassist"]}, "Failure controls differ")
    for slide, count in [("he",3511),("if",2965),("paper",4729)]:
        s = q["slides"][slide]
        require(s["spots"]==4992 and s["originally_selected"]==count and s["after_edits"]==count-1 and
                s["all_final_tissue_flags_and_region_assignments_equal_independent"] and s["browser_and_java_region_exports_byte_equal"], "Selection checks differ")
        if slide!="paper":
            require(s["reference-fit"]["validated_marker_centers"]==5547 and s["reference-fit"]["maximum_shift_from_saved_pixels"]<0.01, "Landmark comparison failed")
    for path, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/path).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Changed source "+path)
    refs = read(ROOT/DIR/"REFERENCE-GCS.json")
    require(len(refs)==10 and all(r["full_generation_readback"] and r["crc32c"] and r["generation"] for r in refs.values()), "Reference recovery incomplete")
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    source=read(ROOT/SOURCE)
    if cache:
        require(collect(cache)["loupe-browser"]==source,"Published full-text census differs")
    roles=source["papers"]
    require(roles.keys()==SCOPES.keys(),"Unexpected paper population")
    tool=next(t for t in inventory if t["id"]=="loupe-browser")
    provider=next(t for t in registry if t["id"]=="loupe-browser")
    require(tool["implementation_status"]=="missing","Unexpected prior status")
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles:
            continue
        use=next(t for t in paper["tools"] if t["tool_id"]=="loupe-browser")
        review=next(t for t in ledger["reviews"] if t["tool_id"]=="loupe-browser" and t["pmcid"]==paper["pmcid"])
        for row in [use,review]:
            require(row["evidence_paragraph_sha256"]==roles[pid]["primary"]["paragraph_sha256"],"Paper anchor differs")
            row["implementation_scope_note"]=SCOPES[pid]
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                native_component_available=True,public_CLI_available=True,global_CLI_dispatch_available=True,source_build_required=True,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0,
                current_documentation=GUIDE,current_qualification=QUAL,paper_role_coverage=SCOPES,
                validation_note="14,976 spots checked. Browser and Java region exports matched on three slides. Two saved Loupe masks and landmark reconstructions were independently checked.",
                current_paper_role_limits=ACTION)
    statuses=Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,loupe_browser_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(native=46,scoped=235,including_existing_adapters=235+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Updated counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,inventory,summary,ledger,registry])}
    notice=("Classic Visium tissue selections and biopsy barcodes",
            "250 papers · 235 validated tool families (46 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 214 missing labels",
            NOTE,ACTION,"loupe-tools.md","loupe-tools-notice","facsdiva-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,[(tool,roles)],None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):
            sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    nl="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+nl for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    require(not args.apply or args.xml_cache,"Publishing requires the frozen full texts")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
