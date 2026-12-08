"""Admit the independently verified IBDseq r1206 commands into the 250-paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
import tempfile

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import ciri_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "f9fd7e5cd4ac6af97dad1cdce40cec239acc78f9"
SCIENCE = "6135a301822ab4bb61e6b9e55acba2b064dcd0a5"
DIR = "docs/literature/ibdseq/"
SCOPE, REGISTRY, SOURCE = [DIR+n for n in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
ENTRY, GUIDE = "src/main/java/org/jlinalg/cli/IbdseqCli.java", "literature/ibdseq/README.md"
NOTICE = "ibdseq-notice"
NATIVE = ["ibdseq score", "ibdseq prepare-panel"]
UPSTREAM = ["ibdseq detect"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
METHOD = "P078 benchmarked IBDseq on imputed, downsampled ancient human genotypes, comparing precision and recall across coverage and segment-length settings and repeating the analysis with transversions."
NOTES = "P078 reports precision and recall across 50 replicates per condition. Its figures retain plotted means and standard errors. The individual IBDseq replicates remain unavailable. P041 cites the IBDseq method paper in a passage about RefinedIBD and contributes no additional IBDseq use."
DETAIL = ("Java computes IBDseq marker LODs, LD exclusions and segments for selected sample pairs and prepares diploid genotype panels. "
          "The bundled source-built r1206 caller detects IBD between all sample pairs and HBD within individuals.")
OVERVIEW = ("In the independent chromosome 22 panel, 22 trios supplied 44 known parent–child pairs. "
            "Default settings produced 26 IBD segments and none for HBD. Masking measured GQ below 20 increased the number of parent–child pairs with a call from 21 to 31. "
            "A maximum LD r² of 0.5 yielded 368 IBD and 25 HBD segments.")
ACTION = ("Supply a diploid VCF on one chromosome and a fresh output directory. Score selected pairs with sample1 and sample2 columns and use a self-pair for HBD. "
          "The original detector reads GT and ignores GQ. Apply quality filters to genotype calls before detection when needed. "
          "Preserve chromosome names, allele order and coordinate system across inputs. A successful run can have zero segments. SKIP3 reports missing prerequisites. FAIL2 reports invalid data or failed execution.")
NEXT = ("**Next executable priority is READv2 (P071).** The Shimao study used genome-wide pairwise mismatch and a block jackknife to estimate relatedness, with an independent comparison in Supplementary Table 3. "
        "The GPL-3.0 Python implementation reads PLINK genotypes, and the method paper provides public kinship results from a second ancient cohort. "
        "[P071](https://doi.org/10.1038/s41586-025-09799-x) · [READv2 release](https://github.com/GuntherLab/READv2) · [Method and empirical comparison](https://doi.org/10.1186/s13059-024-03350-3)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(previous):
    title, intro, *sections = previous.decode().split("\n\n")
    for a,b in [("**381 tool families**","**382 tool families**"),("133 native Java","134 native Java"),
                ("184 missing labels","183 missing labels"),("ciri/REGISTRY.json","ibdseq/REGISTRY.json")]:
        require(intro.count(a)==1,"Unexpected previous handover: "+a)
        intro=intro.replace(a,b)
    current, = [s for s in sections if s.startswith("**Next executable priority is IBDseq")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 184")]
    eta = old_eta.replace("184","183").replace("171 occur","170 occur")
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed historical ETA links")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    other=[s for s in sections if s not in [current,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](ibdseq/README.md)",OVERVIEW+" "+NOTES+" [Study roles](ibdseq/PAPERS.md) · [Independent family benchmark](ibdseq/REVIEW.md)",ACTION,NEXT,*queue,eta,*other]).encode()


def qualify():
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(path[len(DIR):] for path in paths if path.endswith((".json",".md",".tsv")) and "CLEANUP" not in path)
    required={"README.md","BUILD.json","PAPERS.md","SOURCE-ROLES.json","REVIEW.md","REVIEW-COMPARISON.json",
              "REVIEW-PUBLICATION.json","REVIEW-RETENTION.json","REVIEW-REFERENCES.json","ORIGINAL.md","ORIGINAL-SOURCE.json",
              "ORIGINAL-COMPARISON.json","NATIVE-COMPARISON.json","NATIVE-RETENTION.json","STUDY-FIGURES.json","STUDY-FIGURES.tsv","STUDY-REFERENCES.json"}
    require(required.issubset(names),"Missing frozen science evidence "+str(required.difference(names)))
    hashes, reports={}, {}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        require(raw.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):
            reports[name]=json.loads(raw)
    build=reports["BUILD.json"]
    jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["jar_bytes"]>0,"Missing packaged validation")
    require(build["tests_passed"]==len(build["tests"]) and build["tests_passed"]>=10 and
            reports["ORIGINAL-SOURCE.json"]["rebuilt_jar_sha256"]==build["nested_engine_sha256"], "Packaged engine or focused tests differ")
    native=reports["NATIVE-COMPARISON.json"]
    profiles=native["profiles"]
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and native["prespecified_pairs"]==111 and
            set(profiles)=={"default","less-ld-pruning","low-lod","trimmed","no-ld"} and
            sum(p["compared_marker_scores"] for p in profiles.values())==1034520 and
            all(p["evidence"]["multi_alt"]>0 and p["evidence"]["missing"]>0 for p in profiles.values()) and
            reports["NATIVE-RETENTION.json"]["full_readback"],"Marker-level package comparison differs")
    original=reports["ORIGINAL-COMPARISON.json"]
    require(original["final_package_sha256"]==jar and original["real_sites"]==110940 and original["real_samples"]==99 and
            [(original["cases"][k]["upstream"]["ibd"]["rows"], original["cases"][k]["upstream"]["hbd"]["rows"])
             for k in ("default","exclude-strict","unpruned","null")]==[(304,21),(367,11),(28120,998),(0,0)] and
            reports["ORIGINAL-RETENTION.json"]["full_readback"],"Independent original detector comparison differs")
    figures=reports["STUDY-FIGURES.json"]
    require(figures["status"]=="PASS" and figures["vector_rows"]==160 and figures["se_coordinates"]==320 and
            figures["source_reported_replicates_per_condition"]==50 and "No individual" in figures["interpretation"],
            "Plotted P078 means, precision or replicate scope differs")
    review=reports["REVIEW-COMPARISON.json"]
    require(review["status"]=="PASS" and review["jar_sha256"]==jar and review["panel"]["selected_trios"]==22 and
            set(review["profiles"])=={"default","gt-only","mask-gq20","ld-r2-05","lod-1","error-001"} and
            all(p["equal_scientific_rows_and_log_metrics"] and all(p["byte_identical"].values()) for p in review["profiles"].values()),"Measured family profiles differ")
    require(reports["REVIEW-RETENTION.json"]["full_member_readback"] and
            all(x["full_readback"] for x in reports["REVIEW-REFERENCES.json"]["reusable_public_references"]),"Measured family recovery incomplete")
    study=reports["STUDY-COMPARISON.json"]
    require(study["status"]=="PASS" and study["packaged_jar_sha256"]==jar and
            [(p,study["native_panel_preparation"][p]["metrics"]["matched_variants"]) for p in ("all","transversions")]==[("all",14156),("transversions",2941)] and
            all(p["identical_vcf_header_and_data_rows"] for p in study["native_panel_preparation"].values()) and
            [(study["panels"][p]["outputs"]["ibd"]["rows"],study["panels"][p]["outputs"]["hbd"]["rows"])
             for p in ("hazelton-gt","hazelton-gp99","negative-diploid","eur-merged","eur-transversions")]==[(0,0),(0,0),(0,0),(5851,152),(5665,134)] and
            all(product["identical_row_multiset"] for panel in study["panels"].values() for product in panel["outputs"].values()) and
            reports["STUDY-PRIVATE-RETENTION.json"]["full_member_sha256_readback"],"P078 study panel results differ")
    paper=reports["REVIEW-PUBLICATION.json"]
    require(paper["status"]=="PASS" and paper["uk10k"]["n"]==2432 and paper["phase1_1000_genomes"]["n"]==365,
            "Method study population counts differ")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["screened"]==250 and roles["applications"]==["P078"] and roles["source_roles"]["P041"]["citations"]==["CR76"],"Corpus roles differ")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    with tempfile.TemporaryDirectory() as check:
        outfile=Path(check)/"roles.json"
        runpy.run_path(str(ROOT/"tools/literature/ibdseq/study_roles.py"))["main"](cache,outfile)
        scan=json.loads(outfile.read_bytes())
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"Source re-audit differs")
    record=qualify()
    source=scan["source_roles"]["P078"]
    loc,=source["passages"]
    paper,=[p for p in papers if p["paper_id"]=="P078"]
    item,=[x for x in tools if x["id"]=="ibdseq"]
    provider,=[x for x in registry if x["id"]=="ibdseq"]
    require(item["papers"]==["P078"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected previous status")
    event,=[r for r in paper["tools"] if r["tool_id"]=="ibdseq"]
    review,=[r for r in ledger["reviews"] if r["tool_id"]=="ibdseq" and r["pmcid"]==paper["pmcid"]]
    require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"] and loc["paragraph"]==13,"P078 locator changed")
    for row in (event,review):
        row.update(use_summary=METHOD,implementation_scope_note=NOTES)
        row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,
              role=source["role"],references=source["citations"],reported_version=None,qualified_releases=["r1206"],methods_paragraphs=[13])
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage={"P078":NOTES},
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==170,"Missing singleton census differs")
    summary.update(current_effective_registry=REGISTRY,ibdseq_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path])
        old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="ibdseq"]==[x for x in rows if x[key]!="ibdseq"],"Unrelated row changed in "+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="ibdseq"]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=["P078"],
                 new_observations=0,implementation_scope=DETAIL,required_actions=ACTION,paper_notes={"P078":NOTES},
                 covered_families=["ibdseq"],qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(o) for p,o in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("IBDseq on measured human pedigrees and ancient genomes",census,DETAIL+" "+OVERVIEW+" "+NOTES,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,{"P078":METHOD})],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
