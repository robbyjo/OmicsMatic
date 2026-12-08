"""Qualify the original ExpansionHunter genotyping and native review of P179 and independent human repeats."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import manta_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "425aec1f4551318905025b91d4f2ef944a19efd0"
SCIENCE = "aa7cb2e41e9e8a53ffdf2607e65591d986d2ab9c"
DIR = "docs/literature/expansionhunter/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/expansionhunter/README.md", "src/main/java/org/jlinalg/cli/ExpansionHunterCli.java"
NOTICE = "expansionhunter-notice"
NATIVE = ["expansionhunter review-genotypes","expansionhunter small-genotype","expansionhunter repeat-spectrum"]
UPSTREAM = ["expansionhunter original-genotype"]
COMMANDS = UPSTREAM+NATIVE
PAPERS = ["P179"]
METHODS = {"P179":"Used ExpansionHunter 5.0.0 to genotype known ataxia repeat loci from short-read genomes, including FGF14 and NOTCH2NLC, and examined the ZFHX3 GGC repeat in families and in a population cohort. The authors also used REViewer for visual inspection and ExpansionHunter Denovo 0.9.0 for discovery."}
NOTES = {"P179":"The supplement provides the study catalogs. Access to individual sequencing data usually requires Swedish ethical approval. Table S5 lists 2,299 alleles in 27 repeat classes although its caption reports 2,300 alleles."}
DETAIL = ("ExpansionHunter genotypes known repeats and nearby small variants from aligned reads and a locus catalog. The original 5.0.0 release supplies graph-based genotyping. Three native Java commands review existing JSON or VCF genotypes, estimate neighboring small-variant genotypes from read counts and summarize repeat-class counts.")
OVERVIEW = ("The P179 Table S5 analysis reproduces all 27 printed percentages with its caption denominator. Using the study catalog on 91 public samples reproduced all original JSON and VCF genotype records. Both allele lengths matched the independent haplotype assemblies in 38 of 39 directly comparable donors. In independent public human data, all 865,549 repeat genotypes and 8,978,991 read-support histogram bins matched the original ExpansionHunter JSON. The records included 18,499 haploid calls and 3,023 no-calls. Among comparable genotypes, exact agreement with independent assemblies ranged from 80.9% to 96.9% across the three benchmarks.")
ACTION = ("For original genotyping, supply the 5.0.0 executable, matching catalog and indexed FASTA, and alignments from the same assembly. Seeking mode needs coordinate-sorted alignments and an index named alongside the full alignment filename. Streaming accepts unindexed reads. Select the sample sex explicitly. Check caller.log for missing mates, unpaired reads, unsummarized STR alignments and HTSlib warnings. Regional alignments can omit distant mates. Use the complete alignment and inspect affected loci and reference coordinates. Use the source JSON for read-support histograms and reported ploidy. Use the VCF for the site FILTER and inspect no-calls, incomplete genotypes and low depth before interpretation. "
          "For ZFHX3 size estimates, use the published catalog without a forced AGT interruption. The study showed that forcing an interruption can mis-size uninterrupted expanded alleles. For Table S5 use the reported denominator of 2,300 and retain the one-allele shortfall. SKIP3 identifies a missing prerequisite. FAIL2 identifies invalid input or an unsuccessful operation. Follow the named corrective action in WARNINGS.md.")
NEXT = ("**Next executable priority is ExpansionHunter Denovo (P179).** The authors used its separate 0.9.0 release for genome-wide repeat discovery. Its source and public human STR benchmark outputs are available. A separate high-impact statistical candidate is RE2C (P123). The authors used the Lin–Sullivan fixed-effect method for overlapping GWAS. The GPL-3.0 source provides summary estimates, standard errors and a correlation matrix for independent validation. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. Their historical runtimes and applicable terms still need verification. Image Studio/Lite occurs in six papers and its current edition requires registration. "
        "[P179](https://doi.org/10.1016/j.ajhg.2023.11.008) · [ExpansionHunter Denovo 0.9.0](https://github.com/Illumina/ExpansionHunterDenovo/releases/tag/v0.9.0) · [P123](https://doi.org/10.1038/s41588-026-02741-5) · [RE2C](https://github.com/cuelee/RE2C)")

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]); require(intro.count(was)==1,"Unrecognized previous handover census")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("manta/REGISTRY.json","expansionhunter/REGISTRY.json")
    headline=["**365 tool families**","126 native Java families","239 upstream integrations","200 missing labels","3,010 cataloged paper–tool observations","[Effective registry](expansionhunter/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Handover census and effective registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is ExpansionHunter")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 201 ")]
    eta=old_eta
    for a,b in [("remaining 201 named tools","remaining 200 named tools"),("fixed list of 201 in about 3.0","fixed list of 200 in about 3.0"),
                ("2.0–6.7 weeks","1.9–6.7 weeks"),("7.6 weeks if","7.5 weeks if"),
                ("Of the 201 outstanding labels on December 8, 188","Of the 200 outstanding labels on December 8, 187")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](expansionhunter/README.md) · [Native inputs and outputs](expansionhunter/NATIVE.md) · [5,760 small-variant likelihood checks](expansionhunter/MODEL-RECOVERY.json)",OVERVIEW+" "+NOTES["P179"]+" [Study](expansionhunter/PAPERS.md) · [Independent comparison](expansionhunter/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","NATIVE.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "MODEL-VALIDATION.json","MODEL-RECOVERY.json","ORIGINAL-NATIVE-SMALL.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json",
              "STUDY-NATIVE.json","STUDY-PUBLISHED.json","STUDY-PUBLIC-CONTROLS.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","REVIEW-PACKAGE.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json","REVIEW-SOURCE.json","REVIEW-SOURCES.json","REVIEW-TRUTH.json"}
    require(required.issubset(names),"Missing scientific evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Current scientific record differs from freeze: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];jar=build["jar_sha256"];code=build["implementation_commit"]
    require(build["status"]=="PASS" and build["tests_passed"]>=12 and build["jar_bytes"]>0,"Packaged scientific build missing")
    for stem,wanted in build["source_sha256"].items():
        f="src/main/java/org/jlinalg/cli/"+stem+".java"
        require(sha(raw_git(code,f))==wanted and (ROOT/f).read_bytes().replace(b"\r\n",b"\n")==raw_git(code,f).replace(b"\r\n",b"\n"),"Changed implemented source: "+f)
    roles=reports["SOURCE-ROLES.json"]
    role=roles["source_roles"]["P179"]
    require(roles["articles"]==250 and list(roles["source_roles"])==PAPERS and
            [p["index"] for p in role["passages"]]==[6,7,28,46] and role["method_references"]==["bib14","bib17"],
            "P179 direct source role changed")
    source=reports["REVIEW-SOURCE.json"]; package=reports["REVIEW-PACKAGE.json"]
    truth=reports["REVIEW-TRUTH.json"]["groups"]
    totals=Counter()
    for p in package["groups"].values():
        require(p["status"]=="PASS" and p["no_call_warning"],"Native output or no-call warning missing")
        totals.update(p["counts"])
    require(totals==Counter(genotypes=865549,table_fields=16445431,histogram_bins=8978991,
                            read_observations=36824235,CALLED=862526,NO_CALL=3023) and
            source["groups"]["HG002"]["ploidy"]["1"]==18499 and
            package["paired"]["repeat_records"]==7 and package["paired"]["small_variant_records"]==6,
            "Native genome-wide and regional genotype comparison changed")
    require(sum(v["counts"]["same_reported_copy_counts"] for v in truth.values())==798786 and
            sum(v["counts"]["same_reported_confidence"] for v in truth.values())==798786 and
            sum(v["counts"]["published_histogram_sums_exact"] for v in truth.values())==2388606 and
            [truth[k]["counts"]["complete_genotype_equal_assembly_truth"] for k in ("positive_loci","negative_loci","HG002")]==[125527,140853,395350],
            "Published genotypes, intervals or independent assembly concordance changed")
    require(reports["REVIEW-REFERENCES.json"]["reference"]["complete_readback"] and
            reports["REVIEW-SOURCES.json"]["source_objects"]==587 and reports["REVIEW-SOURCES.json"]["all_crc32c_and_generations_verified"] and
            reports["REVIEW-RETENTION.json"]["all_members_fully_reread"] and reports["REVIEW-RETENTION.json"]["scientific_files"]==618,
            "Independent human genotype sources or private retention incomplete")
    orig=reports["ORIGINAL-COMPARISON.json"]; diag=reports["ORIGINAL-DIAGNOSTICS.json"]; model=reports["MODEL-VALIDATION.json"]
    require(len(orig["profiles"])==7 and sum(p["variants"] for p in orig["profiles"].values())==80 and
            sum(p["graph_bam_sam_records"] for p in orig["profiles"].values())==23832 and
            sum(p["source_warnings"]["missing_mates"] for p in orig["profiles"].values())==39 and
            all(p["original_json_identical"] and p["vcf_all_headers_fields_order_identical"] and p["graph_bam_all_fields_and_multiplicities_identical"]
                for p in orig["profiles"].values()) and
            model["cases"]==1440 and model["max_abs_log10_lr_error"]<1e-10 and
            reports["MODEL-RECOVERY.json"]["cases"]==5760 and reports["MODEL-RECOVERY.json"]["jar_sha256"]==jar and
            reports["MODEL-RECOVERY.json"]["max_abs_log10_lr_error"]<1e-10 and
            reports["ORIGINAL-NATIVE-SMALL.json"]["genotype_matches"]==6 and len(diag["cases"])>=13 and
            diag["original_runtime_index_control_exit"]=={"shortened_bai":1,"appended_csi":0},
            "Tagged runtime, measured original small-variant checks or error handling incomplete")
    require(len(reports["ORIGINAL-REFERENCES.json"]["references"])==6 and all(v["fully_reread"] for v in reports["ORIGINAL-REFERENCES.json"]["references"]) and
            reports["ORIGINAL-RETENTION.json"]["members"]==124 and reports["ORIGINAL-RETENTION.json"]["all_members_fully_reread"], "Original runtime or input custody incomplete")
    study=reports["STUDY-NATIVE.json"]; clinical=reports["STUDY-PUBLISHED.json"]; donors=reports["STUDY-PUBLIC-CONTROLS.json"]
    require(study["external_published_catalog_calls"]==study["exact_complete_JSON_matches"]==study["exact_VCF_header_and_data_matches_excluding_date"]==91 and
            [(v["denominator"],v["classes"],v["within_printed_rounding"],v["unallocated_warning"]) for v in study["independent_S5_profiles"]]
            ==[(2299,27,26,False),(2300,27,27,True)] and
            clinical["sum_listed_alleles"]==2299 and clinical["source_S5_caption_alleles"]==2300 and
            donors["matched_diploid_both_lengths_exact"]==38 and donors["matched_diploid_donors"]==39 and
            donors["matched_alleles_multiset"]==77 and donors["matched_allele_denominator"]==78,
            "P179 published class counts or independent population validation changed")
    require(len(reports["STUDY-REFERENCES.json"]["objects"])==5 and all(v["complete_generation_readback"] for v in reports["STUDY-REFERENCES.json"]["objects"]) and
            reports["STUDY-PRIVATE-RETENTION.json"]["files"]==1412 and reports["STUDY-PRIVATE-RETENTION.json"]["all_members_verified_by_complete_readback"], "P179 recovery evidence incomplete")
    bridge=build["comparison_package"]; earlier=bridge["jar_sha256"]
    first=json.loads(raw_git(bridge["build_record_commit"],DIR+"BUILD.json"))
    native_classes={"org/jlinalg/cli/"+n+".class" for n in
                    ("ExpansionHunterCli","ExpansionHunterJson","ExpansionHunterReview","ExpansionHunterVcf","ExpansionHunterSpectrum","ExpansionHunterSpectrum$Group")}
    require(first["jar_sha256"]==earlier==package["jar_sha256"]==study["jar_sha256"] and
            native_classes.issubset(bridge["unchanged_class_files"]) and all(
                first["packaged_class_sha256"][c]==build["packaged_class_sha256"][c] for c in native_classes) and
            model["jar_sha256"] in (earlier,jar) and orig["jar_sha256"]==diag["jar_sha256"]==reports["ORIGINAL-NATIVE-SMALL.json"]["jar_sha256"]==jar,
            "Original runtime or restored native result comparison does not bind to the qualified JAR")
    require(all(reports[name].get("status")=="PASS" for name in required if name.endswith(".json") and name in reports and "status" in reports[name]),"Scientific evidence is incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/expansionhunter/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"ExpansionHunter corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="expansionhunter"]
    provider,=[x for x in registry if x["id"]=="expansionhunter"]
    require(item["papers"]==["P179"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="expansionhunter"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="expansionhunter" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P179 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="5.0.0",comparison_version="5.0.0")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==187,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,expansionhunter_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="expansionhunter"]==[x for x in rows if x[key]!="expansionhunter"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="expansionhunter"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("ExpansionHunter repeat genotyping and read-support review",census,DETAIL+" "+OVERVIEW+" "+NOTES["P179"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"ExpansionHunter",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
