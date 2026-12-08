"""Publish and verify coverage of two historical leeHom releases in the fixed 250-paper methods catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import haproh_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "48b0fde017eed2ca3dd763bdf82c4f01d65bb2a1"
SCIENCE = "ab4022ac4da87a648a937c41a61527f72c34f882"
DIR = "docs/literature/leehom/"
GUIDE = "literature/leehom/README.md"
SCOPE, REGISTRY, SOURCE = [DIR+f for f in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
ENTRY = "src/main/java/org/jlinalg/cli/LeehomCli.java"
NOTICE = "leehom-notice"
NATIVE = ["leehom process"]
UPSTREAM = ["leehom original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
METHODS = {
    "P025": "Removed sequencing adapters and merged forward and reverse human reads with leeHom v1.1.5 before index assignment and alignment. Supplementary Tables S1.2–S1.5 report sequenced fragments, merged sequences and length-filtered survivors.",
    "P071": "Trimmed adapters and merged paired-end reads before nuclear and mitochondrial alignment. The authors report a minimum 11 bp overlap and retained merged fragments at least 30 bp long. Deposited BAM program headers identify the original Shimao revision."
}
NOTES = {
    "P025": "Across 237 surviving read pairs from seven Ranis libraries, v1.1.5 merged 29 with its default settings and two in ancient-DNA mode. Both profiles retained all merged products at the 30 bp study threshold. Eight of ten complete screening BAMs matched their published unique-fragment counts. The full assays lack original pre-merge mates.",
    "P071": "The Shimao BAM program records identify revision fa36f20. The recorded command kept all 1,880 residual pairs in five processed libraries. Three complete mapped BAMs contained 258,349 singletons at least 30 bp long. The archived data cannot reconstruct the original mates of already merged reads."
}
DETAIL = ("Native Java trims single reads, reconstructs fragments from paired human reads and their Phred scores, and applies study overlap and length filters to merged reads. "
          "The original adapter runs the historical C++ Ranis v1.1.5 and Shimao fa36f20 releases. Both commands accept FASTQ and BAM.")
OVERVIEW = ("The original Altai Neanderthal data contain 50,000 read pairs. The historical program trimmed and merged 40,540 pairs, "
            "merged 7,376 by partial overlap, kept 1,955 as pairs and flagged 129 dimers. Independent BAM replays check read order, base qualities, tags, duplicate handling and aligned human reads.")
ACTION = ("Use adjacent, name-matched mates or single reads with the library's adapters and Phred encoding. For the Shimao protocol, select fa36f20 and request minimum overlap 11 and minimum retained length 30. "
          "The multi driver nominally counts paired FASTQ clusters twice in Total. The original counter can lose concurrent increments. Use manifest.json for the true cluster count. "
          "For SKIP3, restore the named input or configure the required historical executable. For FAIL2, read WARNINGS.md and check mate ordering, alignment status and quality encoding before retrying.")
NEXT = ("**Next executable priority is ANGSD (P002 and P071).** Both studies used male X-chromosome data to estimate nuclear contamination. "
        "The published ANGSD workflow starts from BAM base counts, supplies human X allele frequencies and mappability resources, and reports likelihood and jackknife estimates. "
        "[P002 and P071 source evidence](readv2/ADDITIONAL-ROLES.json) · [ANGSD implementation](https://github.com/ANGSD/angsd) · [Workflow and expected outputs](https://popgen.dk/angsd/index.php/Contamination)")
FOLLOW = ("**ContamMix also has two verified paper applications (P045 and P071).** Both estimated mitochondrial contamination. "
          "ContamMix uses mitochondrial consensus and fragment data, while ANGSD’s cataloged applications estimate nuclear contamination on the male X. "
          "[Two direct uses](readv2/ADDITIONAL-ROLES.json)")

def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    for left,right in [("**384 tool families**","**385 tool families**"),("136 native Java","137 native Java"),
                       ("190 missing labels","189 missing labels"),("haproh/REGISTRY.json","leehom/REGISTRY.json")]:
        require(intro.count(left)==1,"Prior coverage sentence differs: "+left)
        intro=intro.replace(left,right)
    current,=[s for s in sections if s.startswith("**Next executable priority is leeHom")]
    old_next,=[s for s in sections if s.startswith("**ANGSD is the next two-paper")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 190")]
    # Rates use 132 baseline labels over 14 days, 30/103 during each week and a net fall from 258 to 205.
    eta=old_eta.replace("190","189").replace("7.2 weeks","7.1 weeks").replace("nine occur in two papers","eight occur in two papers")
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Historical ETA links changed")
    queue=[s for s in sections if s.startswith(("**Also queued for human GWAS","**Other candidates.","**Higher-use vendor"))]
    other=[s for s in sections if s not in [current,old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](leehom/README.md)",OVERVIEW+" [BAM comparisons](leehom/IO.md)",
                        " ".join(NOTES.values())+" [Study comparisons](leehom/PAPERS.md)",ACTION,NEXT,FOLLOW,*queue,eta,*other]).encode()

def source_audit(cache):
    scan=runpy.run_path(str(ROOT/"tools/literature/leehom/study_roles.py"))["audit"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()) and scan["status"]=="PASS" and scan["screened"]==250
            and scan["direct"]==list(METHODS) and scan["method_citation_only"]==[],"Historical source audit differs")
    return scan

def qualify():
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".json",".md",".tsv")) and "CLEANUP" not in p)
    needed={"README.md","IO.md","PAPERS.md","ORIGINAL.md","SOURCE-ROLES.json","BAM-COMPARISON.json","BAM-REFERENCES.json",
            "STUDY-EVIDENCE.json","STUDY-REPLAY.json","STUDY-WHOLE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
            "NATIVE-RESULTS.json","NATIVE-RETENTION.json","ORIGINAL-RETENTION.json","ORIGINAL-COMPARISON.json","ORIGINAL-SOURCE.json","ORIGINAL-REFERENCE.json","ORIGINAL-SENSITIVITY.json","PACKAGE.json"}
    require(needed.issubset(names),"Missing frozen evidence "+str(needed.difference(names)))
    hashes,reports={},{}
    for name in names:
        content=raw_git(SCIENCE,DIR+name)
        require(content.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Checkout differs from frozen "+name)
        hashes[name]=sha(content)
        if name.endswith(".json"):reports[name]=json.loads(content)
    bam=reports["BAM-COMPARISON.json"]
    profiles=bam["profiles"]
    require(bam["status"]=="PASS" and sorted(profiles)==sorted(["altai","shimao-revision","retained-single","reversed-tags",
            "multi-reversed-tags","failed-keys","mapped-pairs"]) and sum(v["all_records"]["matched_records"] for v in profiles.values())==212287,
            "Seven measured BAM profiles differ")
    require(all(v["verified_after_both_runs"] and v["report_matches"] and v["all_records"]["matching"] and
            v["all_records"]["original_canonical_sha256"]==v["all_records"]["native_canonical_sha256"] and v.get("selection_metrics_match",True)
            and v.get("selected_records",{}).get("matching",True) for v in profiles.values()),"Original and packaged BAM comparisons differ")
    jar,={v["package_sha256"] for v in profiles.values()}
    ref=reports["BAM-REFERENCES.json"]["1000-genomes-mapped"]
    require(ref["sha256"]==ref["full_readback_sha256"] and ref["records"]==2324 and profiles["mapped-pairs"]["input_sha256"]==ref["sha256"] and
            reports["ORIGINAL-REFERENCE.json"]["full_readback"],"GCS reference or HG00096 generation differs")
    require(profiles["retained-single"]["original_report"]["Trimmed SR"]==39588 and profiles["failed-keys"]["original_report"]["Failed Key"]==2048 and
            profiles["altai"]["original_report"]["Merged (trimming)"]==40540 and profiles["altai"]["original_report"]["Merged (overlap)"]==7376,
            "Source report differs")
    study=reports["STUDY-EVIDENCE.json"]
    require(study["P025"]["ENA_runs"]==120 and study["P025"]["complete_screening_BAMs"]==10 and study["P025"]["matched_published_unique_counts"]==8 and
            study["P071"]["archive_inventory"]==396 and study["P071"]["readable"]==163 and study["P071"]["unavailable"]==233,"Archive census differs")
    comparisons=study["historical_comparisons"]
    require([(r["paper"],r["pairs"],r["merged"],r["equal_quality_conflicting_consensus_calls"]) for r in comparisons]==
            [("P025",237,29,34),("P025",237,2,1),("P071",1880,0,0)]
            and all(r["channel_membership_and_phred_agree"] for r in comparisons),"Residual study-pair results differ")
    require(reports["STUDY-WHOLE.json"]["status"]=="PARTIAL" and reports["STUDY-WHOLE.json"]["P025_tables"][0]["all_reported_rows"]["rows"]==68,
            "Published P025 table census or archive limitations differ")
    build=reports["PACKAGE.json"]
    native,original=reports["NATIVE-RESULTS.json"],reports["ORIGINAL-COMPARISON.json"]
    require(build["final_jar_sha256"]==jar==native["jar_sha256"]==original["package_sha256"] and not build["github_actions_used"] and
            build["focused_tests"]=={"org.jlinalg.cli.LeehomKernelTest":4,"org.jlinalg.cli.LeehomOriginalTest":4,"org.jlinalg.cli.LeehomProcessTest":6},
            "Final package, frozen classes or test totals differ")
    require(native["status"]==original["status"]=="PASS" and original["physical_clusters"]==50000 and len(original["profiles"])==6
            and len(native["benchmarks"])==9 and all(v["status"]=="PASS" and v["jar_sha256"]==jar for v in native["benchmarks"].values())
            and set(native["studies"])==set(METHODS) and all(v["status"]=="PASS" and v["jar_sha256"]==jar for v in native["studies"].values()),
            "Original, native or study workflow results differ")
    source=reports["ORIGINAL-SOURCE.json"]["historical"]
    require(source["P025"]["revision"]=="31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0" and source["P071"]["revision"]=="fa36f20cd8720ebb596c155a8ea1bdd716a7e69e" and
            reports["ORIGINAL-SENSITIVITY.json"]["comparisons"]["v115_ordinary_clock"]["reads.fq.gz"]["different_bases"]==220,
            "Source pin or ordinary-clock sensitivity differs")
    require(reports["NATIVE-RETENTION.json"]["full_member_readback"] and reports["ORIGINAL-RETENTION.json"]["full_readback"] and
            reports["STUDY-PRIVATE-RETENTION.json"]["complete_member_readback"] and all(v["complete_generation_readback"]
                for v in reports["STUDY-REFERENCES.json"]["objects"]),"Study and reference data recovery receipts missing")

    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=source_audit(cache)
    record=qualify()
    item,=[x for x in tools if x["id"]=="leehom"]
    provider,=[x for x in registry if x["id"]=="leehom"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Prior coverage differs")
    source_proof=json.loads(raw_git(BASE,"docs/literature/readv2/ADDITIONAL-ROLES.json"))["families"]["leehom"]["papers"]
    for pid,role in METHODS.items():
        paper,=[p for p in papers if p["paper_id"]==pid]
        event,=[r for r in paper["tools"] if r["tool_id"]=="leehom"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="leehom" and r["pmcid"]==paper["pmcid"]]
        source=source_proof[pid]
        require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"] and
                source["doi"]==paper["doi"] and source["pmcid"]==paper["pmcid"],"Historical source locator differs for "+pid)
        for row in [event,review]:
            row.update(use_summary=role,implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                        initial_record="docs/literature/readv2/ADDITIONAL-ROLES.json",qualified_releases=["1.1.5" if pid=="P025" else "fa36f20"])
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    frequencies=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:174,2:8,3:3,4:1,5:1,6:2},"Missing label frequency distribution differs")
    summary.update(current_effective_registry=REGISTRY,leehom_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path])
        old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="leehom"]==[x for x in rows if x[key]!="leehom"],"Unrelated row changed in "+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="leehom"]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=list(METHODS),
                 new_observations=0,missing_labels_by_paper_count=frequencies,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 covered_families=["leehom"],qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(o) for p,o in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    study=" ".join(pid+" "+note for pid,note in NOTES.items())
    notice=("leeHom read trimming and paired-fragment reconstruction",census,DETAIL+" "+OVERVIEW+" "+study,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
