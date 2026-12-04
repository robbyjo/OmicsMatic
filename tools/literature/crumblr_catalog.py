"""Verify the fixed 250-paper corpus and publish the source-qualified crumblr workflow."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import dreamlet_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "1fd9e9d2281246896e1b9bf5a5368e54828ad624"
DIR = "docs/literature/crumblr/"
SOURCE, QUAL, REGISTRY = (DIR+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/CrumblrCli.java"
SCOPE = ("Native historical and modern centered log ratios, precision weights and variance stabilization, "
         "with upstream weighted models and covariate-adjusted age trends.")
ACTION = ("Use 0.99.6 for the lifespan paper. Review the paired effect tables before drawing study conclusions. "
          "Cohort-level numerical agreement with upstream software exceeds agreement with the published effects. "
          "Internal-node, MERFISH and mediation analyses remain open.")


def totals():
    return dict(prior.totals(),scoped_families=262,native=52,missing_labels=199)


def transition(cache):
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Unexpected predecessor catalog")
    source = read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={k:re.compile(r"\b"+k+r"\b",re.I) for k in ("variancepartition","dreamlet","crumblr")})
    roles = source["roles"]["crumblr"]
    atlas = next(p for p in papers if p["paper_id"]=="P021")
    tree = ET.fromstring(gzip.decompress((cache/(atlas["pmcid"]+".xml.gz")).read_bytes()))
    require(any(re.search(r"crumblr.{0,160}v\.0\.99\.6", " ".join("".join(p.itertext()).split()), re.I)
                for p in tree.findall(".//sec/p")) and roles["P021"]["version_reported"]=="0.99.6",
            "Published crumblr version changed")
    qual = read(ROOT/QUAL)
    require(set(qual["original_versions"])=={"0.99.6","1.4.5"} and len(qual["direct"])==10,"Incomplete runtime evidence")
    checks = [x for run in qual["direct"].values() for x in run.values()]
    require(sum(x["values"] for x in checks)==281572 and all(x["max_scaled_difference"]<1e-8 for x in checks),
            "Direct comparison failed")
    require(qual["study"]["lifespan_nuclei"]==1307674 and qual["study"]["lifespan_donors"]==284 and
            sum(x["effects"] for x in qual["publication"]["case-control"].values())==270,"Incomplete study benchmark")
    refs = read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(refs)==7 and all(v["full_generation_readback"] and v["bytes"]>0 and v["generation"].isdigit()
                                and len(v["sha256"])==64 for v in refs.values()),"Incomplete public reference recovery")
    tool = next(t for t in tools if t["id"]=="crumblr")
    definition = next(t for t in registry if t["id"]=="crumblr")
    require(set(roles)==set(tool["papers"])=={"P021","P024"} and tool["implementation_status"]=="missing","Unexpected source-use census")
    definition.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,
                implementation_scope=SCOPE,current_documentation="docs/crumblr.md",current_qualification=QUAL,
                source_role_qualification=SOURCE,public_CLI_available=True,global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    for pid,role in roles.items():
        paper = next(p for p in papers if p["paper_id"]==pid)
        use, = [u for u in paper["tools"] if u["tool_id"]=="crumblr"]
        review, = [u for u in ledger["reviews"] if u["tool_id"]=="crumblr" and u["pmcid"]==paper["pmcid"]]
        for row in (use,review):
            row.update(version_reported_near_name=role["version_reported"],implementation_scope_note=role["scope"],
                       source_role_qualification=dict(record=SOURCE,attribution="study methods"))
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,crumblr_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=262,native=52,upstream=210,including_existing_adapters=262+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog accounting differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    groups=[(tool,{pid:dict(r,primary=r["named_paragraphs"][0]) for pid,r in roles.items()})]
    notice=("Crumblr cell-composition models",
            "250 papers · 262 validated tool families (52 native, 210 upstream) · 2,625 reviewed observations · 186 pending observations · 199 missing labels",
            SCOPE,ACTION,"crumblr.md","crumblr-notice","dreamlet-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
