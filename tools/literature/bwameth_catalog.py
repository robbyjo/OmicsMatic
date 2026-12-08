"""Publish the independently checked BWA-meth workflows and the additional P174 tool census."""
import argparse
from collections import Counter
from importlib import import_module
import json
import re
from pathlib import Path
import subprocess

import ibis_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
roles = import_module("bwa-meth.additional_roles")
study_roles = import_module("bwa-meth.study_roles")
BASE = "78d5be16ca93a71c59ea8e97b2da6279f293ac12"
SCIENCE = "b9823ddc7aeca389692599cc94298e50cb81c44b"
DIR = "docs/literature/bwa-meth/"
SOURCE, ADDITIONS, SCOPE, REGISTRY = [DIR+x for x in ("SOURCE-ROLES.json","ADDITIONAL-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/BwaMethCli.java"
GUIDE = "literature/bwa-meth/README.md"
NOTICE = "bwa-meth-notice"
NATIVE = ["bwa-meth prepare-reference","bwa-meth convert-reads"]
UPSTREAM = ["bwa-meth index","bwa-meth align"]
METHODS = {"P174":"Used BWA-meth to align trimmed, paired-end enzymatic methyl-sequencing reads from peripheral blood to GRCh38 before duplicate marking and methylation calling."}
DETAIL = ("BWA-meth aligns bisulfite or enzymatically converted reads while preserving their original sequence and cytosine-conversion strand. "
          "The original BWA-meth 0.2.2 workflow indexes references and aligns single-end, paired or interleaved FASTQ with BWA MEM. "
          "Native Java prepares the converted reference and reads. SAMtools can also create a coordinate-sorted BAM.")
NOTES = ("The P174 study workflow pins BWA-meth 0.2.2, BWA 0.7.17 and SAMtools 1.11. "
         "The study’s raw participant reads and deduplicated alignments were unavailable for an exact alignment replay. "
         "Independent human methylation reads were used to check the aligner. Among the 598 selected regions in the supplement, 585 had higher methylation in cases and 13 had lower methylation. MethylDackel supplied the methylation calls.")
ACTION = ("Use the same human assembly for indexing and alignment and keep the original FASTQ mate order. "
          "For original alignment install BWA-meth 0.2.2, BWA and SAMtools. Version 0.2.2 strips leading lowercase r/f characters from mapped contig names and truncates headers at a colon. One control relabeled 388 real alignments to an all-N decoy. Rename affected contigs consistently in the reference and annotations before indexing. P174’s samtools view -m 4G applies a four-base read filter. Optional BAM sorting here retains all reads. Inspect mapped counts, strand tags and warnings "
          "before interpreting methylation rates. For unmapped records with the reverse flag, 0.2.2 keeps the original sequence and reverses qualities. This affected 277 of 50,000 measured primary reads. Recover these reads from the original FASTQ. SKIP3 identifies a missing file or runtime. FAIL2 identifies an invalid input, incomplete output or failed run.")
INTAKE = ("The source review added 19 reported software uses across 12 papers. Seven newly named tools remain pending: "
          "seaborn and Image Studio/Lite (six papers each), BayesDel and VEST4 (two each), and MethylDackel, metilene and MutPred2 (one each). "
          "The P174 audit records recruitment, database and deposition roles separately from analysis software. "
          "Tools present only in the linked pipeline and BWA-meth’s internal aligner are identified in the source record.")
NEXT = ("**Next priority is seaborn (six papers).** Documented operations include regression and kernel-density plots in P009, "
        "PCA and clustered heatmaps in P014, and methylation clustermaps in P174. The upstream plotting package and public numerical outputs "
        "allow comparisons of the plotted data and clustering. Image Studio/Lite also appears in six papers and needs its appropriate vendor edition. "
        "[seaborn](https://github.com/mwaskom/seaborn) · [P174](https://doi.org/10.1016/j.ajhg.2025.12.004)")
LEGACY = "BWA-meth for bisulfite data remains pending."
CURRENT = "Use the separate BWA-meth 0.2.2 index and alignment workflow for converted methylation data."


def totals():
    n = prior.totals()
    count = len(roles.FAMILIES)
    new_uses = sum(len(f[3]) for f in roles.FAMILIES.values())
    return dict(n, named_labels=n["named_labels"]+count, provider_definitions=n["provider_definitions"]+count,
                observations=n["observations"]+new_uses, reviewed_uses=n["reviewed_uses"]+new_uses,
                scoped_families=n["scoped_families"]+1, upstream=n["upstream"]+1, missing_labels=n["missing_labels"]+count-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    before, after = prior.totals(), totals()
    for label, k in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{:,} cataloged paper–tool observations","observations"),
                     ("{} named tools","named_labels"),("{} missing labels","missing_labels")]:
        old=label.format(before[k])
        require(intro.count(old)==1,"Unexpected handover count: "+old)
        intro=intro.replace(old,label.format(after[k]))
    intro=intro.replace("ibis/REGISTRY.json","bwa-meth/REGISTRY.json")
    previous, = [x for x in sections if x.startswith("**Next priority is BWA-meth")]
    old_eta, = [x for x in sections if x.startswith("**Estimated time for the remaining 202 ")]
    eta=old_eta
    for old,new in [("remaining 202 named tools","remaining 208 named tools"),("fixed list of 202 in","fixed list of 208 in"),
                    ("234 to 202,","234 to 208,"),("Of the 202 outstanding","Of the 208 outstanding"),
                    ("132 labels in the original missing list gained validated implementations.",
                     "132 labels in the original missing list gained validated coverage through 130 implementations and two verified aliases. One additional label was removed."),
                    ("The two individual weeks resolved 30 and 103 labels,","The two individual weeks resolved 30 and 103 labels (101 implementations and two verified aliases in the second week),"),
                    ("3.1 weeks","3.2 weeks"),("2.0–6.7","2.0–6.9"),("7.2 weeks","8.3 weeks"),("190 occur","192 occur")]:
        require(eta.count(old)==1,"Unexpected historical ETA wording: "+old)
        eta=eta.replace(old,new)
    urls=r"\]\(([^)]+)\)"
    require(re.findall(urls,eta)==re.findall(urls,old_eta) and eta.count("omics-2023-2026")==3,
            "Historical/current inventory links changed")
    queue=[x for x in sections if x.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[x for x in sections if x not in [previous,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands and results](bwa-meth/README.md)",NOTES+" [P174 evidence](bwa-meth/PAPERS.md)",
                        ACTION,INTAKE+" [New paper roles](bwa-meth/ADDITIONAL-ROLES.json)",NEXT,*queue,eta,*history]).encode()


def qualify():
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".json",".md",".tsv")) and "CLEANUP" not in p)
    required={"README.md","BUILD.json","NATIVE.md","PAPERS.md","SOURCE-ROLES.json","ADDITIONAL-ROLES.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-CONTIG-NAMES.json","ORIGINAL-CONTIG-GUARDS.json",
              "ORIGINAL-INDEPENDENT.json","ORIGINAL-RUNTIME.json","ORIGINAL-DIRECT.json","ORIGINAL-RETENTION.json",
              "ORIGINAL-REFERENCES.json","ORIGINAL-DIAGNOSTICS.json","STUDY-NATIVE.json",
              "STUDY-DMR.json","STUDY-ACCESS.json","STUDY-FIGURE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json"}
    require(required <= set(names),"Missing frozen science: "+str(required-set(names)))
    hashes, records={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(local==raw or local.replace(b"\r\n",b"\n")==raw,"Evidence changed after publication: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):
            records[name]=json.loads(raw)
    build=records["BUILD.json"]
    require(build["status"]=="PASS" and records["SOURCE-ROLES.json"]["direct_applications"]==["P174"]
            and records["ADDITIONAL-ROLES.json"]["reviewed_new_observations"]==19,"Incomplete source or build qualification")
    jar=build["jar_sha256"]
    original=records["ORIGINAL-COMPARISON.json"]
    require(original["jar_sha256"]==jar and original["alignments"]["human-paired"]["unmapped_reverse_records_and_warning_checked"]==277
            and original["status"]=="PASS" and original["historical_runtime"]=="0.2.2/0.7.17-r1188/1.11"
            and len(original["index"])==3 and len(original["alignments"])==8 and len(original["read_conversion"])==6
            and all(len(v["unchanged_original_index_files"])==7 for v in original["index"].values())
            and all(all(r.get(k)=="identical" for k in ("fields_and_optional_tags","scientific_headers"))
                    and r["same_row_order"] for case in original["alignments"].values() for r in [case["alignment.sam"],case["alignment.bam"]]),
            "Original reference, read conversion or full alignment equivalence differs")
    study=records["STUDY-NATIVE.json"]
    require(study["jar_sha256"]==jar and study["status"]=="PASS" and study["public_reference_windows"]==598 and
            study["converted_records"]==1196 and study["native_original_and_adapter_byte_identical"] and
            len(study["original_and_packaged_index_comparison"])==5 and
            study["release_view_minimum_records"]["4G"]==study["release_view_minimum_records"]["4"],
            "Released study windows, original indices or the historical query-length filter changed")
    regions=records["STUDY-DMR.json"]
    require(regions["status"]=="PASS" and regions["regions"]==598 and
            (regions["counts"]["case_higher"],regions["counts"]["case_lower"],regions["counts"]["fully_targeted"])==(585,13,510),
            "Published region table or target overlap differs")
    original_names=records["ORIGINAL-CONTIG-NAMES.json"]["cases"]
    require(set(original_names)=={"baseline","r_prefix","f_prefix","region_colon","alias"} and
            all((v["primary"],v["mapped_primary"])==(512,388) for v in original_names.values()) and
            original_names["alias"]["all_n_decoy"], "Original contig-name discrepancy differs")
    retention=records["ORIGINAL-RETENTION.json"]
    diagnostics=records["ORIGINAL-DIAGNOSTICS.json"]
    require(retention["jar_sha256"]==jar and retention["members"]==28 and retention["complete_archive_and_every_member_verified"]
            and diagnostics["jar_sha256"]==jar and len(diagnostics["cases"])==4
            and {k:v["exit_code"] for k,v in diagnostics["cases"].items()}=={"missing-interpreter":3,"missing-executable":3,"wrong-release":3,"modified-index":2},
            "Original scientific archive, final executable or actual negative controls differ")
    guards=records["ORIGINAL-CONTIG-GUARDS.json"]
    require(guards["status"]=="PASS" and guards["jar_sha256"]==jar and len(guards["checks"])==14 and
            build["tests_passed"]==21 and len(build["windows_tests_skipped"])==1 and len(build["windows_tests_passed"])==20 and
            records["STUDY-PRIVATE-RETENTION.json"]["second_full_readback"] and records["STUDY-REFERENCES.json"]["status"]=="PASS" and
            not build["github_actions_used"] and build["linux_checksum_verified"],"Admission or retention diagnostics incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM)


def add_missing(papers, ledger, tools, registry, proof):
    by_id={p["paper_id"]:p for p in papers}
    groups=[]
    for tid,(name,pattern,role,applications) in roles.FAMILIES.items():
        require(all(r["id"]!=tid for r in tools+registry),"Already present: "+tid)
        scope="The source-reviewed applications of "+name+" have no validated operation in this toolbox."
        provider=dict(id=tid,name=name,pattern=r"(?i:(?<![A-Za-z0-9_])(?:"+pattern+r")(?![A-Za-z_]))",
                      role=role,current_coverage="missing",existing_source=None,coverage_note=scope)
        registry.append(provider)
        item=dict(provider,papers=sorted(applications),paper_count=len(applications),implementation_status="missing",
                  implementation_source=None,implementation_scope=scope,source_role_qualification=ADDITIONS,
                  validation_note="Pending implementation and independent original-software validation.")
        tools.append(item)
        groups.append((item,{pid:descr for pid,(_,_,descr) in applications.items()}))
        for pid in applications:
            proof_row=proof["applications"][tid][pid]
            paper=by_id[pid]
            loc=proof_row["primary"]
            require(proof_row["pmcid"]==paper["pmcid"] and proof_row["xml_sha256"]==paper["xml_sha256"],"Source paper mismatch")
            entry=dict(tool_id=tid,analysis_role=role,use_summary=proof_row["use_summary"],implementation_scope_note=scope,
                       evidence_section=loc["section"],evidence_paragraph_index=loc["index"],matched_text=loc["matched_text"],
                       evidence_paragraph_sha256=loc["sha256"],evidence_selection="individually-reviewed-primary-paragraph",
                       evidence_locator=paper["fulltext_url"]+" (section: "+loc["section"]+")",
                       source_role_qualification=dict(record=ADDITIONS,role="reported score comparison" if pid=="P103" else "applied software",
                                                      paragraphs=[p["index"] for p in proof_row["passages"]]))
            paper["tools"].append(dict(entry,tool=name,version_reported_near_name=proof_row["version"],
                                       review_status="usage-summary-reviewed; paper-wide-completeness-review-open"))
            ledger["reviews"].append(dict(entry,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=proof_row["version"]))
    return groups


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    applied,additions=study_roles.audit(cache),roles.audit(cache)
    require(applied==json.loads((ROOT/SOURCE).read_bytes()) and additions==json.loads((ROOT/ADDITIONS).read_bytes()),"Source census changed")
    scope=qualify()
    src=applied["source_roles"]["P174"]
    paper,=[p for p in papers if p["paper_id"]=="P174"]
    item,=[t for t in tools if t["id"]=="bwa-meth"]
    provider,=[t for t in registry if t["id"]=="bwa-meth"]
    require(item["papers"]==["P174"] and item["implementation_status"]==provider["current_coverage"]=="missing","Original coverage changed")
    entry,=[t for t in paper["tools"] if t["tool_id"]=="bwa-meth"]
    review,=[t for t in ledger["reviews"] if t["tool_id"]=="bwa-meth" and t["pmcid"]==paper["pmcid"]]
    require(src["sha256"]==entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"],"P174 method changed")
    for t in (entry,review):
        t.update(use_summary=METHODS["P174"],implementation_scope_note=NOTES,source_role_qualification=dict(
            record=SOURCE,role=src["role"],reported_executable_version=None,pipeline_environment_version="0.2.2"))
    status="upstream-adapter-validated"
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage={"P174":NOTES},
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    groups=add_missing(papers,ledger,tools,registry,additions)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==192,"Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY,bwa_meth_scope=SCOPE,implementation_status_counts=dict(counts),
                   paper_tool_observations=n["observations"],reviewed_tool_uses=n["reviewed_uses"],pending_tool_use_reviews=0,distinct_named_tools=n["named_labels"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checks=reconcile_named_coverage(tools,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    touched={"bwa-meth",*roles.FAMILIES}
    for current,name,key in [(tools,META[1],"id"),(registry,prior.REGISTRY,"id"),(ledger["reviews"],META[7],"tool_id")]:
        old=json.loads(before[name]);old=old["reviews"] if name==META[7] else old
        require([r for r in old if r[key] not in touched]==[r for r in current if r[key] not in touched],"Unrelated record changed: "+name)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"] not in touched]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper content changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=["P174"],
                 implementation_scope=DETAIL,required_actions=ACTION,paper_notes={"P174":NOTES},new_observations=19,
                 new_named_tools={t:sorted(k[3]) for t,k in roles.FAMILIES.items()},new_pending_labels=7,
                 qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("BWA-meth alignment of converted human methylation reads",census,DETAIL+" P174 "+NOTES+" "+INTAKE,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS),*groups],None,notice))
    for path in [*META[3:7],*META[8:]]:
        require(after[path].count(LEGACY.encode())==1,"Historical BWA marker changed: "+path)
        after[path]=after[path].replace(LEGACY.encode(),CURRENT.encode())
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    a=parser.parse_args();before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
