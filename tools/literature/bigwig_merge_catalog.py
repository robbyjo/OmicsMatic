"""Qualify the P113 UCSC bigWigMerge entry against immutable source and empirical evidence."""
import argparse
from collections import Counter
import hashlib
import json
import re

import bamscale_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "91b9612df5dd2b085ba153ebe2b76b61406a79c4"
DIR = "docs/literature/bigwig-merge/"
REGISTRY = DIR + "REGISTRY.json"
SCOPE = DIR + "CATALOG-SCOPE.json"
ROLES = DIR + "STUDY-SOURCE-ROLES.json"
GUIDE = "literature/bigwig-merge/PAPERS.md"
NOTICE = "bigwig-merge-notice"
TOOL, PAPER = "ucsc-bigwigmerge", "P113"
PMCID, DOI = "PMC12695661", "10.1038/s41588-025-02404-x"
XML = "2d4b5622d8bbbac3a8f7eab9653c9f66a3c6e393b0d7b912870ad4650873a4e0"
PARAGRAPH = "1e3964ffb9cc57f6ccc712741db98b758d8af2ae8cfd130cf2f0b9799b5e4dab"
SECTION = "Methods / Processing of EU-seq data"
ENTRY = "src/main/java/org/jlinalg/cli/BigWigMergeCli.java"
ALGORITHM = "src/main/java/org/jlinalg/genetics/BigWigMerge.java"
FINAL_JAR = "02e2c47abeb5d269d2c3a7f08a47f1615893b068b82acc83114f55ac8e215242"
ORIGINAL_COMMIT = "864846249d1323e9d51366ea37d6b3684b0abc9b"
NATIVE, UPSTREAM = ["bigwig-merge"], []
STATUS = "native-subset-validated"
ROLE = ("P113 names bigWigMerge and deepTools for EU-seq gene tracks and describes scaling factors "
        "derived from sense-transcript DESeq2 analysis. The Methods leave the executable version, "
        "arguments and order of merging, scaling and file conversion unspecified.")
DETAIL = ("The native command merges local BigWig tracks into bedGraph using UCSC sum or maximum "
          "semantics. It supports threshold, adjustment, clipping and input lists.")
QUAL = ("The P113 comparison uses the deposited CC71 control and AGB1-only forward and reverse EU-seq tracks. Each tested merge "
        "has an independent original UCSC result. Reproducing the historical figures also requires "
        "the authors’ exact track inputs, commands and scaling order.")
ACTION = ("Check the chromosome lengths in the source headers. The P113 tracks have one extra base on each of 21 nuclear chromosomes relative to UCSC mm10. Supply compatible shared lengths. Set threshold explicitly "
          "when zero or negative signal matters. The default retains values strictly greater than zero. "
          "The maximum operation starts at zero. Use a separate conversion step when binary BigWig output "
          "is needed. For an empty output, check the threshold and the input list. For SKIP3, restore permissions. "
          "For FAIL2, check the source format, shared lengths and whether the destination already exists.")
HEADLINE = ("250 papers · 601 named tools · 414 validated families (164 native, 250 upstream) · "
            "3,077 reviewed observations · 0 pending · 164 missing labels")


def totals():
    base = previous.totals()
    return dict(base, scoped_families=base["scoped_families"]+1, native=base["native"]+1,
                missing_labels=base["missing_labels"]-1)


def load_base():
    before = {p: raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor census changed")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    return before,papers,tools,summary,ledger,registry


def update_records(papers,tools,summary,ledger,registry):
    tool, = (r for r in tools if r["id"]==TOOL)
    provider, = (r for r in registry if r["id"]==TOOL)
    paper, = (r for r in papers if r["paper_id"]==PAPER)
    use, = (r for r in paper["tools"] if r["tool_id"]==TOOL)
    review, = (r for r in ledger["reviews"] if r["tool_id"]==TOOL)
    require((paper["doi"],paper["pmcid"],paper["xml_sha256"])==(DOI,PMCID,XML) and review["pmcid"]==PMCID,
            "Frozen P113 record changed")
    require((use["evidence_section"],use["evidence_paragraph_index"],use["matched_text"],
             use["version_reported_near_name"])==(SECTION,79,"bigWigMerge",None)
            and use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==PARAGRAPH,
            "P113 source role changed")
    require(tool["papers"]==[PAPER] and tool["implementation_status"]==provider["current_coverage"]=="missing",
            "Unexpected predecessor for UCSC bigWigMerge")
    for row in (use,review):
        row["source_role_qualification"] = dict(method_review=ROLES,paper_release=None,
                                                paper_parameters=None,scaling_order_reported=False)
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    tool.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,current_documentation="docs/"+GUIDE,public_CLI_available=True,
                global_CLI_dispatch_available=True,source_role_qualification=ROLES,source_roles_reviewed=1,
                paper_role_coverage={PAPER:ROLE},validation_note=ACTION,study_validation_note=QUAL,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,bigwig_merge_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,registry)==n,"Post-migration totals or providers differ")
    return tool,use


def unchanged(before,papers,tools,ledger,registry):
    old_papers=json.loads(before[META[0]])
    old_ledger=json.loads(before[META[7]])
    # The existing locator, use summary and scope note remain byte-for-byte equivalent as JSON values.
    def without_added_role(rows,nested=False):
        clean=[]
        for r in rows:
            row=r.copy()
            if nested:
                row["tools"]=without_added_role(row["tools"])
            elif row["tool_id"]==TOOL:
                row.pop("source_role_qualification",None)
            clean.append(row)
        return clean
    require(without_added_role(papers,True)==without_added_role(old_papers,True),"Existing paper roles changed")
    require(without_added_role(ledger["reviews"])==without_added_role(old_ledger["reviews"])
            and dict(ledger,reviews=[])==dict(old_ledger,reviews=[]),"Previous source reviews changed")
    for path,rows in ((META[1],tools),(previous.REGISTRY,registry)):
        require([r for r in json.loads(before[path]) if r["id"]!=TOOL]==[r for r in rows if r["id"]!=TOOL],
                "Unrelated tool or provider changed: "+path)


def verify_evidence(study):
    require(study and re.fullmatch(r"[0-9a-f]{40}",study),"Provide the full immutable evidence commit with --study")
    pins={}
    def read(name):
        raw=raw_git(study,DIR+name)
        pins[name]=hashlib.sha256(raw).hexdigest()
        return json.loads(raw) if name.endswith(".json") else raw

    build=read("BUILD-FINAL.json")
    jar=build["jar_sha256"]
    require(build["status"]=="PASS" and jar==FINAL_JAR and build["total_tests"]>0
            and build["packaged_entry_checks"] and not build["hosted_actions_used"],"Missing packaged-entry evidence")
    sources=build["source_sha256_lf"]
    require(all(p in sources for p in (ENTRY,ALGORITHM)),"Missing native CLI/algorithm source pin")
    for path,digest in sources.items():
        actual=hashlib.sha256(raw_git(study,path).replace(b"\r\n",b"\n")).hexdigest()
        require(actual==digest,"Build source changed: "+path)
    roles=read("STUDY-SOURCE-ROLES.json")
    require(roles["status"]=="PASS" and roles["frozen_papers"]==250 and roles["reported_tool_version"] is None
            and roles["reported_tool_command"] is None and "DESeq2" in roles["role"] and "deepTools" in roles["role"],"Paper screen is incomplete")
    mention,=roles["mentions"]
    require((mention["paper"],mention["xml_sha256"],mention["paragraph_sha256"],mention["section"],mention["paragraph"])
            ==(PAPER,XML,PARAGRAPH,SECTION,79),"P113 source evidence differs from the frozen observation")

    original=read("ORIGINAL-QUALIFICATION.json")
    require(original["status"]=="PASS" and original["jar_sha256"]==jar and original["source_commit"]==ORIGINAL_COMMIT
            and original["successful_cases"]>0 and original["failure_cases"]>0 and original["casewise_bedgraph_bytes_identical"]
            and original["utility"]=="bigWigMerge v2" and original["successful_cases"]==len(original["cases"])>=27
            and original["failure_cases"]==len(original["failures"])>=6,"Original release comparisons or failure cases incomplete")
    require(sum(c["rows"] for c in original["cases"].values())>=2691 and
            all(c["native_exit"]!=0 and all(v!=0 for v in c["kent_exit"].values()) for c in original["failures"].values()),
            "Original and native edge-case or error checks are incomplete")
    real=read("STUDY-QUALIFICATION.json")
    require(real["status"]=="passed" and real["series"]=="GSE262520" and real["assembly"]=="mm10"
            and real["jarSha256"]==jar and real["ucscRelease"]=="v479"
            and real["ucscSha256"]==original["executables"]["v479"]["bigWigMerge"]=="668cf4df8e99373e643c966086ef75953fa7b79bc079396a5cd738c61c67570c"
            and {case["condition"] for case in real["cases"]}=={"control","agb1"} and len(real["cases"])==2,"Expected measured complementary P113 conditions")
    for case in real["cases"]:
        require(re.fullmatch(r"[0-9a-f]{64}",case["originalSha256"]) and case["originalSha256"]==case["nativeSha256"]
                and case["intervals"]>0 and case["bases"]>=case["intervals"] and case["probeBases"]>0
                and case["sourceChromosomes"]==case["outputChromosomes"]==22 and all(case["probeCategories"][k]>0 for k in
                ("2_stored_inputs","suppressed","above_threshold")) and set(case["sourceMinusUcscLength"])=={*(f"chr{i}" for i in range(1,20)),"chrX","chrY","chrM"}
                and all(d==(0 if chrname=="chrM" else 1) for chrname,d in case["sourceMinusUcscLength"].items()),
                "Incomplete real-track interval or independent point comparison")
    require(len({c["originalSha256"] for c in real["cases"]})==len(real["cases"]),"Study conditions reused the same output")
    for name in ("STUDY-REFERENCES.json","ORIGINAL-REFERENCES.json"):
        reference=read(name)
        if name=="STUDY-REFERENCES.json":
            require(reference["series"]=="GSE262520" and reference["assembly"]=="mm10"
                    and len(set(reference["public_bigwigs"]))==22 and len(reference["references"])==5
                    and set(reference["conditions"])=={"control","agb1"},"Unexpected deposited track inventory")
            for condition,samples in (("control",{"GSM8970950","GSM8970951"}),("agb1",{"GSM8970952","GSM8970953"})):
                data=reference["conditions"][condition]
                require({r["accession"] for r in data["condition_metadata"]}==samples
                        and len(data["files"])==2 and all(f in reference["public_bigwigs"] for f in data["files"])
                        and next(c["files"] for c in real["cases"] if c["condition"]==condition)==data["files"],
                        "Deposited condition-level track sources changed")
        else:
            require(reference["utility"]=="bigWigMerge v2" and reference["installer_verified"]["all_four_binaries_identical"]
                    and {c["embedded_build_version"] for c in reference["upstream_controls"]}=={479,506},
                    "Both authentic Kent controls must be independently restorable")
        objects=reference["references"] if name=="STUDY-REFERENCES.json" else [reference["bundle"]]
        require(reference["status"]=="PASS" and objects and all(str(r["generation"]).isdigit() and r["bytes"]>0
                and r["complete_generation_readback"] and re.fullmatch(r"[0-9a-f]{64}",r["sha256"])
                for r in objects),"Missing full generation-specific readback for "+name)
    sizes=read("STUDY-DICTIONARY.json")
    ref=sizes["reference"]
    require(sizes["status"]=="PASS" and sizes["source"]["sha256"]==ref["sha256"]==
            "55463d59f400b2c8260d100f4b521800ee773fa9711fe3f6dad9c7887db2574f"
            and ref["complete_generation_readback"] and str(ref["generation"]).isdigit(),
            "UCSC mm10 comparator dictionary lacks exact-generation verification")
    read("NATIVE.md")
    read("PAPERS.md")
    read("ORIGINAL.md")
    return dict(study=study,jar_sha256=jar,evidence_sha256=pins,study_series="GSE262520",paper_reported_version=None,
                historical_track_reproduction_verified=False,study_cases=len(real["cases"]),
                original_successes=original["successful_cases"],original_failures=original["failure_cases"])


def handover(raw):
    blocks=raw.decode().split("\n\n")
    for old,new in (("**413 tool families**","**414 tool families**"),("163 native","164 native"),
                    ("165 missing labels","164 missing labels"),("bamscale/REGISTRY.json","bigwig-merge/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Predecessor handover changed at "+old)
        blocks[1]=blocks[1].replace(old,new,1)
    index,=(i for i,t in enumerate(blocks) if t.startswith("**Remaining software priorities.**"))
    covered="UCSC bigWigMerge is the next accessible track utility. P113 names it and deposits 22 EU-seq bigWigs for an independent comparison. "
    require(covered in blocks[index],"Current software priorities changed")
    blocks[index]=blocks[index].replace(covered,"",1).replace("[P113 tracks](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262520) · ","",1)
    entry=ROLE+" "+DETAIL+" "+QUAL+" [Study and command guide](bigwig-merge/PAPERS.md)"
    warnings=ACTION+" [Original utility checks](bigwig-merge/ORIGINAL.md)"
    return "\n\n".join(blocks[:2]+[entry,warnings]+blocks[2:]).encode()


def transition(study=None,preflight=False):
    before,papers,tools,summary,ledger,registry=load_base()
    tool,use=update_records(papers,tools,summary,ledger,registry)
    unchanged(before,papers,tools,ledger,registry)
    hand=handover(before[HANDOVER])
    if preflight:
        return dict(previous_catalog=BASE,counts=totals(),unrelated_records_unchanged=True,qualified_family_credit=1,
                    new_native_family_credit=1,new_upstream_family_credit=0,status="PREFLIGHT_ONLY",
                    scientific_evidence_admitted=False,writes=0)
    scope=verify_evidence(study)
    scope.update(status="PASS",previous_catalog=BASE,counts=totals(),applied_papers=[PAPER],new_observations=0,
                 native_commands=NATIVE,upstream_commands=UPSTREAM,public_commands=NATIVE+UPSTREAM,
                 previous_status="missing",implementation_status=STATUS,qualified_family_credit=1,new_native_family_credit=1,
                 new_upstream_family_credit=0,implementation_scope=DETAIL,required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={p:encode(x) for p,x in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=hand
    group=(tool,{PAPER:{"use_summary":use["use_summary"],"primary":{"section":SECTION,"sha256":PARAGRAPH}}})
    notice=("UCSC bigWigMerge and the P113 EU-seq tracks",HEADLINE,ROLE+" "+DETAIL+" "+QUAL,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[group],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",help="Full immutable commit containing tested code and empirical comparisons")
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preflight",action="store_true",help="Verify count delta and preserve existing roles in memory")
    mode.add_argument("--plan",action="store_true",help="Verify immutable evidence and preview outputs in memory")
    mode.add_argument("--apply",action="store_true",help="Apply the verified migration to matching predecessor files")
    mode.add_argument("--check",action="store_true",help="Check all generated files and catalog hashes")
    args=parser.parse_args()
    if args.preflight:
        result=transition(preflight=True)
    else:
        before,after=transition(args.study)
        if not args.plan:
            update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        result=dict(counts=totals(),evidence=args.study,paths=sorted(after),applied=args.apply)
    print(json.dumps(result,sort_keys=True))
