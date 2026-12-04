"""Verify the five independently identified ChimeraX paper roles and publish the human LDL workflow."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import majiq_cat_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="79f4f690a788ceeda6fca63083478f57fb7d6180"
DIR="docs/literature/chimerax/"
QUAL,REGISTRY,SOURCE=[DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES")]
ENTRY="src/main/java/org/jlinalg/cli/ChimeraXCli.java"
PATTERN=r"Chimera[\s-]*X"
SCOPE=("Original ChimeraX 1.6.1 offscreen protein cartoons, map overlays, per-residue density sampling "
       "and AlphaFold PAE-domain assignment. Qualified on deposited human LDL structures and a human MTTP prediction.")
ACTION=("Use a licensed private runtime and check the offscreen graphics dependencies. The authors' apoB prediction-error matrix "
        "and original camera settings remain unavailable. Domain validation used a separately identified human MTTP control.")


def totals():
    return dict(prior.totals(),scoped_families=264,upstream=211,missing_labels=197,
                observations=2812,reviewed_uses=2630,pending_uses=182)


def transition(cache):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Unexpected previous catalog")
    source=read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={"chimerax":re.compile(PATTERN,re.I)})
    roles=source["roles"]["chimerax"]
    require(set(roles)=={"P012","P026","P028","P030","P057"} and roles["P028"]["version_reported"]=="1.6.1","Source census differs")
    refs=read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(refs)==11 and all(v["full_generation_readback"] and v["bytes"]>0 and v["generation"].isdigit()
                                 and len(v["sha256"])==64 for v in refs.values()),"Incomplete GCS readback")
    q=read(ROOT/QUAL)
    require(q["runtime"].startswith("UCSF ChimeraX 1.6.1") and
            set(q["scenes"])=={"primary","alternative","focused","model-only"} and
            sum(v["compared_density"] for v in q["scenes"].values())==12767 and
            all(v["max_density_difference"]<0.0001 and v["nonbackground_pixels"]>1000 for v in q["scenes"].values()),
            "Incomplete original scene comparison")
    control=q["pae_control"]["profiles"]
    require(set(control)=={"default","custom"} and all(v["residues"]==894 and v["membership_differences"]==0
                                                      for v in control.values()),"PAE control results differ")
    tool=next(t for t in tools if t["id"]=="chimerax")
    definition=next(t for t in registry if t["id"]=="chimerax")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys()-{"P057"},"Unexpected previous paper uses")
    definition.update(pattern=PATTERN,current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                papers=sorted(roles),paper_count=len(roles),source_roles_reviewed=len(roles),source_role_qualification=SOURCE,
                current_documentation="docs/chimerax.md",current_qualification=QUAL,public_CLI_available=True,global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0,
                validation_note="Independent Gemmi density and coordinate comparisons and exact domain-membership checks.")
    added=next(p for p in papers if p["paper_id"]=="P057")
    require(not any(u["tool_id"]=="chimerax" for u in added["tools"]),"Duplicate spaced-name record")
    anchor=roles["P057"]["named_paragraphs"][0]
    added["tools"].append(dict(tool_id="chimerax",tool=tool["name"],usage_context="analysis-method-description",
                               evidence_paragraph_sha256=anchor["paragraph_sha256"],
                               evidence_locator=added["fulltext_url"]+" (section: "+anchor["section"]+")"))
    rendered=review_uses(papers,ledger,"chimerax",roles,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,chimerax_qualification=QUAL,implementation_status_counts=dict(statuses),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers),reviewed_tool_uses=len(ledger["reviews"]))
    summary["pending_tool_use_reviews"]=summary["paper_tool_observations"]-summary["reviewed_tool_uses"]
    summary["integration_family_counts"].update(scoped=264,native=53,upstream=211,including_existing_adapters=264+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog accounting differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("ChimeraX visualization and PAE domain analysis",
            "250 papers · 264 validated tool families (53 native, 211 upstream) · 2,630 reviewed observations · 182 pending observations · 197 missing labels",
            SCOPE,ACTION,"chimerax.md","chimerax-notice","majiq-cat-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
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
