"""Reconcile the P023 MACS3 subcommand with its existing family in the fixed 250-paper corpus."""
import argparse
from collections import Counter
import hashlib
import json
import re

import biobambam2_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=previous.ROOT,previous.META,previous.DATA,previous.SUMS,previous.HANDOVER
raw_git,encode=previous.raw_git,previous.encode
BASE="44ad0b6049e28c998c61ec9d1bae3f7bf40ed305"
DIR="docs/literature/macs3-hmmratac/"
REGISTRY,SCOPE=DIR+"REGISTRY.json",DIR+"CATALOG-SCOPE.json"
GUIDE,NOTICE="literature/macs3-hmmratac/PAPERS.md","macs3-hmmratac-notice"
ENTRY="src/main/java/org/jlinalg/cli/Macs3Cli.java"
TOOL,ALIAS="macs","hmmratac"
NATIVE=["track-peaks","macs3 filterdup","macs3 hmmratac-decode"]
UPSTREAM=["macs3 hmmratac"]
ALIASES=["macs3 hmmratac","macs3 hmmratac-decode"]
PF="5f0d5f51a732f50c13a5cc691a1ef600519252540110e9d0a67c219ddfa356b7"
HEADLINE="250 papers · 601 named tools · 412 validated families (162 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 166 missing labels"
LEGACY=("Native track-peaks thresholds a supplied bedGraph and was compared with 129 MACS3 3.1.0 bdgpeakcall runs. "
        "Windows alignment-based callpeak validation failed. Its runtime limits are recorded in MACS_RUNTIME_STATUS.md.")
FAMILY=("Java filters paired ATAC fragments and decodes compatible saved three-state models, including peak refinement. "
        "The original MACS3 3.0.3 hmmratac executable trains and applies Gaussian or Poisson models. The 3.0.3 refinement omits its last eligible open region before scoring. "+LEGACY)
ALIAS_NOTE=("P023 names the MACS3 3.0.3 hmmratac subcommand for RPE1 and Jurkat accessibility peaks. "
            "This label shares the MACS family. The standalone Java HMMRATAC program has no paper attribution here.")
ACTION=("Install MACS3 3.0.3 in a private Python environment or supply --macs3. Supply paired BAMs or three-column "
        "MACS fragment intervals on the matching assembly. Inspect WARNINGS.md, cutoff diagnostics and model convergence. "
        "SKIP3 identifies missing software or input. FAIL2 identifies invalid data or an unsuccessful fit.")
P023="PMC12893915"
STUDY_AT_ADMISSION=(
    "P023 reports MACS3 3.0.3 duplicate filtering and hmmratac narrow-peak calling. "
    "At software qualification, both the RPE1 and Jurkat reconstructions are pending. "
    "The independent software benchmarks used publicly available yeast data. The authors did not deposit their called peaks "
    "or fully specify the model settings, so historical peak reproduction is unverified. "
    "PAPERS.md tracks the two human reconstructions separately.")

def totals():
    return dict(previous.totals(),missing_labels=166)

def records(rows,name):
    value,=[r for r in rows if r["id"]==name]
    return value

def inputs():
    before={path:raw_git(BASE,path) for path in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[path]) for path in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor counts changed")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    family,alias=records(tools,TOOL),records(tools,ALIAS)
    require(family["implementation_status"]=="native-subset-validated" and family["paper_count"]==32 and
            alias["implementation_status"]=="missing" and alias["papers"]==["P023"],"Previous MACS distribution changed")
    return before,papers,tools,summary,ledger,registry

def patch_role(rr,note):
    require(rr["evidence_paragraph_sha256"]==PF and rr["version_reported_near_name"]=="3.0.3","P023 source changed")
    rr["implementation_scope_note"]=note
    rr["source_role_qualification"]=dict(review=DIR+"STUDY-SOURCE-ROLES.json",family=TOOL,standalone_java_used=False)

def migrate(papers,tools,summary,ledger,registry,qualification):
    family,alias=records(tools,TOOL),records(tools,ALIAS)
    family.setdefault("historical_validation_notes",[]).append(family["validation_note"])
    family["prior_native_source"]=family["implementation_source"]
    family.update(implementation_source=ENTRY,implementation_scope=FAMILY,validation_note=FAMILY+" "+qualification,
                  native_commands=NATIVE,upstream_commands=UPSTREAM,public_commands=NATIVE+UPSTREAM,
                  new_scoped_integration_credit=0,current_documentation="docs/"+GUIDE)
    family["engine_status"].update(hmmratac="MACS3 3.0.3 original executable validated on Linux",
                                  hmmratac_decode="native saved-model inference and peak refinement",
                                  filterdup="native paired-end fragment duplicate filtering")
    alias.update(implementation_status="validated-family-alias",implementation_source=ENTRY,implementation_scope=ALIAS_NOTE,
                 validation_note=ALIAS_NOTE+" "+qualification,public_commands=ALIASES,family_alias_of=TOOL,
                 new_scoped_integration_credit=0,current_documentation="docs/"+GUIDE)
    records(registry,ALIAS).update(family_alias_of=TOOL,new_scoped_integration_credit=0)
    fix=reconcile_named_coverage(tools,registry)
    require(fix["provider_fields_corrected"]==dict(current_coverage=1,existing_source=2,coverage_note=2),"Unexpected provider updates")
    p,=[x for x in papers if x["paper_id"]=="P023"]
    require(p["pmcid"]==P023 and p["doi"]=="10.1038/s41586-025-09866-3","Study identity changed")
    for tid,note in [(TOOL,qualification+" Separately reused MACS2 -log10(q) peak strengths and distance-decay scoring are a distinct P023 operation."),
                     (ALIAS,ALIAS_NOTE+" "+qualification)]:
        use,=[u for u in p["tools"] if u["tool_id"]==tid]
        review,=[u for u in ledger["reviews"] if u["pmcid"]==P023 and u["tool_id"]==tid]
        for row in (use,review): patch_role(row,note)
    summary["implementation_status_counts"]=dict(Counter(t["implementation_status"] for t in tools))
    summary["integration_family_counts"]["validated_alias_labels_excluded_from_extra_credit"]=9
    summary["macs3_hmmratac_qualification"]=SCOPE
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog arithmetic failed")

def unrelated(before,papers,tools,ledger,registry):
    def mask(p):
        return dict(p,tools=[r for r in p["tools"] if p["pmcid"]!=P023 or r["tool_id"] not in {TOOL,ALIAS}])
    def keep(r):
        return r["pmcid"]!=P023 or r["tool_id"] not in {TOOL,ALIAS}
    require([mask(p) for p in papers]==[mask(p) for p in json.loads(before[META[0]])],"Unrelated paper row changed")
    require([r for r in ledger["reviews"] if keep(r)]==[r for r in json.loads(before[META[7]])["reviews"] if keep(r)],
            "Unrelated reviewed row changed")
    for name,rows in [(META[1],tools),(previous.REGISTRY,registry)]:
        require([r for r in rows if r["id"] not in {TOOL,ALIAS}]==[r for r in json.loads(before[name]) if r["id"] not in {TOOL,ALIAS}],
                "Unrelated inventory or provider changed")

def handover(raw,qualification):
    blocks=raw.decode().split("\n\n")
    require(blocks[1].count("167 missing labels")==1 and blocks[1].count("biobambam2/REGISTRY.json")==1,"Prior handover changed")
    blocks[1]=blocks[1].replace("167 missing labels","166 missing labels").replace("biobambam2/REGISTRY.json","macs3-hmmratac/REGISTRY.json")
    i=next(i for i,t in enumerate(blocks) if t.startswith("**Next feasible priority is HMMRATAC"))
    gated=blocks[i][blocks[i].index("BCLConvert (three studies)"):]
    blocks[i]=("**Next feasible cell-line priority is BAMscale in P011.** The study generated reads-per-million END-seq "
               "coverage tracks. Qualify the open-source executable on human paired alignment data, comparing the actual "
               "normalization denominator and interval coverage. [BAMscale](https://github.com/ncbi/BAMscale) · "
               "[P011 methods](https://doi.org/10.1038/s41586-026-11048-8). "+gated)
    return "\n\n".join(blocks[:2]+[ALIAS_NOTE+" "+qualification+" [P023 and validation](macs3-hmmratac/PAPERS.md)"]+blocks[2:]).encode()

def preflight():
    before,papers,tools,summary,ledger,registry=inputs()
    migrate(papers,tools,summary,ledger,registry,STUDY_AT_ADMISSION)
    unrelated(before,papers,tools,ledger,registry)
    return dict(base=BASE,counts=totals(),aliases=9,missing=166,unrelated_MACS_paper_roles_preserved=31,
                next_priority="bamscale",scientific_qualification="pending --study verification",study_reconstruction_at_admission={"RPE1":"pending","Jurkat":"pending"},writes=0)

def evidence(study):
    require(bool(re.fullmatch(r"[0-9a-f]{40}",study or "")),"Supply the full published scientific commit with --study")
    hashes={}
    def read(name):
        data=raw_git(study,DIR+name)
        hashes[name]=hashlib.sha256(data).hexdigest()
        return json.loads(data) if name.endswith(".json") else data
    source=read("STUDY-SOURCE-ROLES.json")
    p=source["papers"]["P023"]
    require(source["status"]=="PASS" and source["frozen_papers"]==250 and source["direct_uses"]==1 and
            source["named_HMMRATAC_papers"]==1 and source["named_MACS3_papers"]==6 and p["primary"]["sha256"]==PF and
            p["primary"]["paragraph_index"]==64 and p["pmcid"]==P023 and p["source_pipeline"]["MACS3"]=="3.0.3",
            "P023 source/runtime identity changed")
    build=read("BUILD-FINAL.json")
    jar=build["jar_sha256"]
    require(build["status"]=="PASS" and re.fullmatch(r"[0-9a-f]{64}",jar) and build["total_tests"]>=27 and
            sum(build["test_groups"].values())==build["total_tests"] and not build["hosted_actions_used"],
            "Missing final package/revisited-chromosome test coverage")
    for path,digest in build["source_sha256_lf"].items():
        require(hashlib.sha256(raw_git(study,path).replace(b"\r\n",b"\n")).hexdigest()==digest,"Source mismatch: "+path)
    names={path.split("/")[-1] for path in build["source_sha256_lf"]}
    require({"Macs3Hmmratac.java","Macs3HmmratacDecode.java","Macs3Filterdup.java","Macs3HmmratacPeaks.java"}<=names,
            "Build lacks required native or upstream sources")
    original=read("ORIGINAL-QUALIFICATION.json")
    cases=original["cases"]
    yeast=["yeast-"+kind+suffix for kind in ["gaussian","poisson"] for suffix in ["","-bedpe","-training","-reuse"]]
    require(original["status"]=="PASS" and original["jar_sha256"]==jar and original["engine"]=="macs3 3.0.3" and
            original["yeast_fragments"]==467908 and len(cases)==13 and all(cases[k]["all_original_files_byte_identical"]
            and cases[k]["peaks"]==(1605 if "gaussian" in k else 1167) for k in yeast) and
            cases["synthetic-zero"]["peaks"]==0 and cases["synthetic-positive"]["peaks"]==39 and
            cases["synthetic-no-training"]["exit"]==2 and cases["synthetic-no-training"]["recovered_diagnostic_sha256"],
            "Independent source, failure or zero-peak comparisons unavailable")
    src=read("ORIGINAL-SOURCE.json"); refs=read("ORIGINAL-REFERENCES.json")
    require(src["status"]==refs["status"]=="PASS" and src["version"]=="3.0.3" and src["commit"]==original["source_commit"],
            "Source-release provenance changed")
    installer=read("ORIGINAL-INSTALLER.json")
    require(refs["archive"]["complete_generation_readback"] and len(refs["archive"]["sha256"])==64 and
            installer["status"]=="PASS" and installer["first_environment_matches_restored"] and len(installer["scientific_cases"])==2,
            "Runtime installation or reference readback unverified")
    filtered=read("FILTERDUP-QUALIFICATION.json")
    require(filtered["status"]=="PASS" and filtered["jar_sha256"]==jar and filtered["accession"]=="SRR1822137" and
            set(filtered["cases"])=={fmt+"-"+cap for fmt in ("BEDPE","BAMPE") for cap in ("all","auto","1")} and
            all(v["unchanged_within_chromosome"] and int(v["counts"]["parsed_fragments"])==467908 for v in filtered["cases"].values()),
            "Native BAMPE/BEDPE filter settings differ from the release controls")
    native=read("NATIVE-QUALIFICATION.json")
    require(native["jar_sha256"]==jar and native["status"]=="PASS","Final-package comparator mismatch")
    require(set(native["cases"])=={"yeast-gaussian","yeast-poisson","synthetic"} and
            all(case["status"]=="PASS" and case["jar_sha256"]==jar and
                set(case["files"])=={"posteriors.tsv","states.bed","accessible_regions.narrowPeak"} and
                all(f["differing_rows"]==0 and f["native_sha256"]==f["original_sha256"] for f in case["files"].values())
                for case in native["cases"].values()),"Native posterior, state or refined peak comparison differs")
    for key,n in (("yeast-gaussian",1605),("yeast-poisson",1167)):
        require(native["cases"][key]["candidate_bins"]==605941 and native["cases"][key]["files"]["accessible_regions.narrowPeak"]["rows"]==n,
                "Published independent yeast control changed: "+key)
    rpe_refs=read("STUDY-REFERENCES.json")
    jurkat_refs=read("JURKAT-REFERENCES.json")
    jurkat_inputs=read("JURKAT-INPUTS.json")
    require(rpe_refs["status"]==jurkat_refs["status"]==jurkat_inputs["status"]=="PASS" and
            rpe_refs["all_generations_fully_read_back"] and
            {"SRR30621812.sra","GSM8506788.hg38.bw"}<={o["filename"] for o in rpe_refs["objects"]} and
            all(o["bytes"]>0 and re.fullmatch(r"[0-9a-f]{64}",o["sha256"]) and
                re.search(r"#[0-9]+$",o["exact_object"]) for o in rpe_refs["objects"]) and
            {"SRR12368304.sra","SRR12368305.sra"}=={o["file"] for o in jurkat_refs["references"]} and
            all(o["bytes"]>0 and re.fullmatch(r"[0-9a-f]{64}",o["sha256"]) and
                o["complete_generation_readback"] and str(o["generation"]).isdigit() for o in jurkat_refs["references"]),
            "Authenticated RPE1 and Jurkat study inputs or exact-generation readback missing")
    zenodo=read("STUDY-ZENODO.json")
    require(zenodo["status"]=="PASS" and zenodo["potential_author_caller_outputs"]==[] and read("STUDY-SUPPLEMENTS.json")["status"]=="PASS",
            "Study output availability or supplement audit changed")
    guide=read("PAPERS.md").decode()
    require(all(word in guide for word in ["RPE1","Jurkat","3.0.3"]),"Study guide lacks cell lines or release")
    qualification=STUDY_AT_ADMISSION
    return dict(status="PASS",evidence_commit=study,evidence_sha256=hashes,package_sha256=jar,paper="P023",
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM,alias_commands=ALIASES,
                release="3.0.3",family_alias_of=TOOL,qualified_family_credit=0,new_native_family_credit=0,new_upstream_family_credit=0,
                prior_alias_status="missing",current_alias_status="validated-family-alias",prior_native_scope="track-peaks",
                standalone_java_attribution=False,study_qualification=qualification,
                study_reconstruction_at_admission={"RPE1":"pending","Jurkat":"pending"},
                authors_exact_peaks_available=False,historical_peak_reproduction_verified=False,
                human_results_family_credit=0,
                human_results_followup={"RPE1":DIR+"STUDY-RESULTS.json","Jurkat":DIR+"JURKAT-QUALIFICATION.json"},
                human_results_update="Publish subsequent study receipts and update PAPERS.md independently. Catalog counts stay fixed.")

def transition(study):
    before,papers,tools,summary,ledger,registry=inputs()
    scope=evidence(study)
    qualification=scope["study_qualification"]
    migrate(papers,tools,summary,ledger,registry,qualification)
    unrelated(before,papers,tools,ledger,registry)
    scope.update(previous_catalog=BASE,counts=totals(),aliases=9,source_sha256=PF,next_priority="bamscale",unchanged_other_MACS_roles=31)
    after={path:encode(value) for path,value in zip([*META[:3],META[7],SCOPE,REGISTRY],
                                                    [papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER],qualification)
    paper=next(p for p in papers if p["paper_id"]=="P023")
    groups=[]
    for tid in (TOOL,ALIAS):
        use=next(u for u in paper["tools"] if u["tool_id"]==tid)
        groups.append((records(tools,tid),{"P023":{"use_summary":use["use_summary"],
                                                  "primary":{"section":use["evidence_section"],"sha256":PF}}}))
    notice=("MACS3 duplicate filtering and HMMRATAC in P023",HEADLINE,FAMILY+" "+ALIAS_NOTE+" "+qualification,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",help="Full immutable scientific qualification commit")
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--preflight",action="store_true",help="Validate the base and count delta without reading final evidence or writing files")
    mode.add_argument("--plan",action="store_true",help="Verify and render without writing")
    mode.add_argument("--apply",action="store_true",help="Apply the qualified migration to its verified predecessor")
    args=parser.parse_args()
    if args.preflight:
        result=preflight()
    else:
        before,after=transition(args.study)
        if not args.plan: update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        result=dict(counts=totals(),paths=sorted(after),evidence_commit=args.study)
    print(json.dumps(result,sort_keys=True))
