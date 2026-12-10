"""Qualify the native BAMscale subset and original adapter against the frozen P011 observation."""
import argparse
from collections import Counter
import hashlib
import json
import re

import macs3_hmmratac_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "a38431b68843eb6090e1afd8812660759f2152d7"
DIR = "docs/literature/bamscale/"
REGISTRY, SCOPE, ROLES = (DIR + f for f in ("REGISTRY.json", "CATALOG-SCOPE.json", "STUDY-SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/BamscaleEndseq.java"
ORIGINAL_ENTRY = "src/main/java/org/jlinalg/cli/BamscaleOriginal.java"
GUIDE, NOTICE = "literature/bamscale/PAPERS.md", "bamscale-notice"
TOOL, PAPER, PMCID, DOI = "bamscale", "P011", "PMC13645644", "10.1038/s41586-026-11048-8"
PARAGRAPH = "d659c392dba8858a03fef54b2d1f5f3bd47b9d02300e9d2beb14707f9717b98c"
XML = "d726c83286905d60fbca3f0c218db7c67a575dc6b8922a05c04ff2fda2b3886e"
AUTHOR_COMMIT = "11d67b12d0700c3a367454540d3570cc4bf15bcd"
UPSTREAM_COMMIT = "faf0bf4af6804f2332c7c1fc58a291faa383bfc8"
NATIVE = ["bamscale endseq"]
UPSTREAM = ["bamscale endseq-original"]
STATUS = "native-subset-validated"
ROLE = ("P011 names BAMscale for reads-per-million END-seq coverage tracks. The executable version is unreported. "
        "The released Snakefile separately generates strand-specific coverage with BEDTools.")
DETAIL = ("Java writes single-end strand-specific RPM BigWigs using the deposited author convention or the "
          "BAMscale 0.0.9 convention. The original 0.0.9 adapter generates positive, negative and log2 tracks "
          "with the tested scaling modes.")
QUAL = ("The qualification includes an independent original executable, native coverage comparisons and "
        "the first 250,000 public P011 vehicle-control reads from SRR39990697. Those results establish the scoped "
        "software behavior. Whole-library reconstruction and agreement with the original paper's tracks "
        "require separate evidence.")
ACTION = ("Supply a coordinate-sorted single-end BAM and the study blacklist for the native author mode. "
          "That mode uses MAPQ ≥3, SAM strand, whole retained-library RPM and per-base coverage. BAMscale "
          "0.0.9 labels the reverse SAM strand positive in its single-end END-seq mode. Its reverse-display operation fails in the original binary; invert the negative track in the viewer. Its original adapter "
          "requires an adjacent index and a matching executable. For a regional BAM, provide the intended "
          "whole-library denominator to the adapter. Read WARNINGS.md for unestimable normalization, upstream "
          "errors or unavailable inputs. SKIP3 identifies missing prerequisites and FAIL2 a failed analysis.")
HEADLINE = ("250 papers · 601 named tools · 413 validated families (163 native, 250 upstream) · "
            "3,077 reviewed observations · 0 pending · 165 missing labels")


def totals():
    base = previous.totals()
    return dict(base, scoped_families=base["scoped_families"]+1, native=base["native"]+1,
                missing_labels=base["missing_labels"]-1)


def load_base():
    before = {n: raw_git(BASE,n) for n in [*META, SUMS, HANDOVER, previous.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(), "Unexpected predecessor census")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    return before,papers,tools,summary,ledger,registry


def update_records(papers,tools,summary,ledger,registry):
    tool, = (r for r in tools if r["id"]==TOOL)
    provider, = (r for r in registry if r["id"]==TOOL)
    paper, = (r for r in papers if r["paper_id"]==PAPER)
    use, = (r for r in paper["tools"] if r["tool_id"]==TOOL)
    review, = (r for r in ledger["reviews"] if r["pmcid"]==PMCID and r["tool_id"]==TOOL)
    require((paper["doi"],paper["pmcid"],paper["xml_sha256"])==(DOI,PMCID,XML)
            and use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==PARAGRAPH
            and use["evidence_section"]=="Methods / END-seq analysis" and use["evidence_paragraph_index"]==61
            and use["version_reported_near_name"] is None, "Original P011 locator changed")
    require(tool["papers"]==[PAPER] and tool["implementation_status"]==provider["current_coverage"]=="missing",
            "BAMscale predecessor changed")
    for row in (use,review):
        row.update(implementation_scope_note=ROLE,source_role_qualification=dict(method_review=ROLES,
                   paper_names_original=True,paper_release=None,author_pipeline_uses_bedtools=True))
    for r in (tool,provider):
        r.setdefault("superseded_coverage_notes",[]).append(r["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    tool.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                public_commands=NATIVE+UPSTREAM,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,current_documentation="docs/"+GUIDE,public_CLI_available=True,
                project_adapter_available=True,global_CLI_dispatch_available=True,source_role_qualification=ROLES,
                source_roles_reviewed=1,paper_role_coverage={PAPER:ROLE},validation_note=ACTION,study_validation_note=QUAL,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools);n=totals()
    summary.update(current_effective_registry=REGISTRY,bamscale_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction=reconcile_named_coverage(tools,registry)
    require(not any(correction["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Post-migration counts or provider fields changed")
    return tool,use


def unchanged(before,papers,tools,ledger,registry):
    def masked_papers(rows):
        return [dict(p,tools=[u for u in p["tools"] if p["paper_id"]!=PAPER or u["tool_id"]!=TOOL]) for p in rows]
    require(masked_papers(papers)==masked_papers(json.loads(before[META[0]])),"Unrelated paper contents changed")
    for old,new,key in [(json.loads(before[META[1]]),tools,"id"),(json.loads(before[previous.REGISTRY]),registry,"id"),
                        (json.loads(before[META[7]])["reviews"],ledger["reviews"],"tool_id")]:
        require([x for x in old if x[key]!=TOOL]==[x for x in new if x[key]!=TOOL],"Unrelated inventory or review changed")
    previous_ledger=json.loads(before[META[7]])
    require(dict(ledger,reviews=[])==dict(previous_ledger,reviews=[]),"Review metadata changed")


def verify_evidence(study):
    require(study and re.fullmatch(r"[0-9a-f]{40}",study),"Supply the immutable scientific and build evidence commit with --study")
    hashes={}
    def read(name):
        raw=raw_git(study,DIR+name)
        hashes[name]=hashlib.sha256(raw).hexdigest()
        return json.loads(raw) if name.endswith(".json") else raw
    build=read("BUILD-FINAL.json");jar=build["jar_sha256"]
    require(build["status"]=="PASS" and re.fullmatch(r"[0-9a-f]{64}",jar)
            and build["total_tests"]>0 and build["packaged_entry_checks"] and not build["hosted_actions_used"],
            "Expected a locally built and tested bundled JAR")
    sources=build["source_sha256_lf"]
    require(ENTRY in sources and ORIGINAL_ENTRY in sources,"Both entry-point implementation files must be pinned")
    for path,dig in sources.items():
        require(hashlib.sha256(raw_git(study,path).replace(b"\r\n",b"\n")).hexdigest()==dig,"Source differs from package: "+path)
    roles=read("STUDY-SOURCE-ROLES.json")
    require(roles["status"]=="PASS" and roles["frozen_papers"]==250 and len(roles["mentions"])==1
            and roles["reported_tool_version"] is None and roles["reported_tool_command"] is None,
            "P011 source consensus or unspecified historical release changed")
    mention,=roles["mentions"]
    require((mention["paper"],mention["pmcid"],mention["doi"],mention["paragraph_sha256"],mention["xml_sha256"],
             mention["section"],mention["paragraph"])==(PAPER,PMCID,DOI,PARAGRAPH,XML,"Methods / END-seq analysis",61)
            and "BEDTools" in roles["deposited_method"],"P011 source locator or code boundary changed")
    inputs=read("STUDY-INPUTS.json")
    require(inputs["status"]=="PASS" and inputs["author_commit"]==AUTHOR_COMMIT
            and inputs["accession"]=="SRR39990697" and inputs["reported_bowtie2"]=="2.2.5.1"
            and inputs["reconstructed_bowtie2"]=="2.2.5","Actual source, control accession or release boundary changed")
    files={row["file"]:row for row in inputs["files"]}
    require(files["Snakefile"]["git_blob"]=="d71246a76756624874dc952a34f9b8a54a5f337f"
            and files["SRR39990697.sra"]["sha256"]=="bb0b9dc7e33ba24b9cf7d4f0a660bf7298c267e239884f61c564324d69ac371c"
            and any(n.endswith("hg19.BLACKLISTED.MERGED.bed") for n in files),"Missing original vehicle run or filter provenance")
    for name in ("STUDY-REFERENCES.json","ORIGINAL-REFERENCES.json"):
        ref=read(name)
        require(ref["status"]=="PASS" and ref["references"] and all(r["complete_generation_readback"]
                and str(r["generation"]).isdigit() and r["bytes"]>0 and len(r["sha256"])==64 for r in ref["references"]),
                "Incomplete exact-generation reference readback: "+name)
    prep=read("STUDY-PREPROCESS-250K.json")
    steps=prep["records"];guard=steps["filter"]
    require(prep["status"]=="PASS" and prep["accession"]=="SRR39990697"
            and all(x["status"]=="PASS" for x in steps.values()) and steps["extract"]["reads"]==250000
            and steps["trim"]["input_reads"]==250000 and guard["author_bed_filter_equals_bam_filter"]
            and guard["retained_records"]==176226 and guard["strands"]=={"+":88066,"-":88160},
            "Bounded P011 extraction, filtering or exact strand counts changed")
    original=read("ORIGINAL-QUALIFICATION.json");native=read("NATIVE-QUALIFICATION.json");real=read("STUDY-QUALIFICATION.json")
    for record in (original,native,real):
        require(record["status"]=="PASS" and record["jar_sha256"]==jar,"Qualification did not exercise this JAR")
    require(original["source_commit"]==UPSTREAM_COMMIT and original["release"]=="v0.0.9" and
            original["matching_bigwigs"]==15 and set(original["cases"])==
            {"fixture-rpm","fixture-unit","fixture-genome","fixture-custom-filter","human-rpm"},
            "Original three-track comparisons incomplete")
    for case in original["cases"].values():
        require(set(case["tracks"])=={"positive","negative","log2"} and
                all(t["sha256"]==t["direct_sha256"]==t["packaged_sha256"] and len(t["sha256"])==64
                    for t in case["tracks"].values()),"One or more original/CLI BigWigs differ")
    limits=original["negative_controls"]
    require(limits["reverse-display"]["upstream_signal"]==11 and limits["reverse-display"]["exit"]==2 and
            limits["missing-runtime"]["exit"]==3 and all(r["no_partial_tracks"] for r in limits.values()),
            "Keep failed reverse visualization and missing prerequisite diagnostics explicit")
    require(native["bamscale_release"]=="0.0.9" and native["bamscale_commit"]==UPSTREAM_COMMIT
            and native["author_pipeline_commit"]==AUTHOR_COMMIT,"Native comparator source changed")
    install=read("ORIGINAL-INSTALLER.json")
    require(install["status"]=="PASS" and install["source_commit"]==UPSTREAM_COMMIT
            and install["initial_binary_sha256"]==native["original_binary_sha256"]
            and install["restored_binary_sha256"]==original["binary_sha256"]
            and install["scientific_receipt_sha256"]==hashes["ORIGINAL-QUALIFICATION.json"],
            "Distinct initial and restored builds must both be attributable to the pinned upstream release")
    require(len(native["cases"])==12
            and set(native["inputs"])=={"designed","gm12878"},"Native and upstream controls have different source identity")
    for panel in ("designed","gm12878"):
        for mode,bins in (("author",1),("bamscale",1),("bamscale",20)):
            cases=[native["cases"][f"{panel}-{mode}-{bins}-{window}"] for window in ("whole","region")]
            require(cases[0]["whole_library_denominator"]==cases[1]["whole_library_denominator"]>0,
                    "Regional analysis lost its full-panel denominator")
            for case in cases:
                require(case["mode"]==mode and case["binsize"]==bins and set(case["tracks"])=={"positive","negative"}
                        and all(t["all_float32_values_and_missingness_exact"] and
                                t["observed_bases"]+t["missing_bases"]>0 for t in case["tracks"].values()),
                        "Exact native strand, value and missingness comparisons incomplete")
    require(real["accession"]=="SRR39990697" and real["sample"]=="first250k" and real["retained_read_counts_match"]
            and real["input_sha256"]==steps["align"]["bam_sha256"] and real["filtered_bed_sha256"]==guard["bed_sha256"]
            and real["retained_records"]==guard["retained_records"]==sum(real["strands"].values())
            and real["strands"]==guard["strands"] and set(real["tracks"])=={"positive","negative"}
            and all(t["first_difference"] is None and t["expected"]==t["native"] and
                    t["expected"]["signal_bases"]>0 and len(t["expected"]["signal_sha256"])==64
                    for t in real["tracks"].values()) and real["whole_study_output_reproduction"] is False,
            "Original author-vs-native P011 source-library comparison unverified")
    read("PAPERS.md")
    return dict(evidence_commit=study,evidence_sha256=hashes,package_sha256=jar,release="0.0.9",paper_reported_version=None,
                original_source_commit=UPSTREAM_COMMIT,author_workflow_commit=AUTHOR_COMMIT,paper_evidence_sha256=PARAGRAPH,
                normalization_scope="Whole retained-library RPM, with separate author and BAMscale strand/bin conventions.",
                study_qualification=QUAL,study_control="SRR39990697",bounded_input_reads=250000,
                bounded_retained_reads=real["retained_records"],bounded_strand_counts=real["strands"],
                bounded_track_sha256={k:t["expected"]["signal_sha256"] for k,t in real["tracks"].items()},
                native_cases=len(native["cases"]),original_bigwigs=original["matching_bigwigs"],
                reverse_display_original_signal=limits["reverse-display"]["upstream_signal"],
                full_library_followup_separate=True,
                historical_track_reproduction_verified=False)


def handover(raw):
    blocks=raw.decode().split("\n\n")
    for old,new in [("**412 tool families**","**413 tool families**"),("162 native","163 native"),
                    ("166 missing labels","165 missing labels"),("macs3-hmmratac/REGISTRY.json","bamscale/REGISTRY.json")]:
        require(blocks[1].count(old)==1,"Predecessor handover changed at "+old)
        blocks[1]=blocks[1].replace(old,new,1)
    i=next(i for i,t in enumerate(blocks) if t.startswith("**Next feasible cell-line priority is BAMscale"))
    marker="BCLConvert (three studies)";require(marker in blocks[i],"Existing priority queue changed")
    blocks[i]='**Remaining software priorities.** UCSC bigWigMerge is the next accessible track utility. P113 names it and deposits 22 EU-seq bigWigs for an independent comparison. The next statistical priority is the univariate MAPIT marginal-epistasis test used by P242. The mvMAPIT package supplies public validation data. [P113 tracks](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262520) · [P242](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461027/) · [mvMAPIT](https://cran.r-project.org/package=mvMAPIT)\n\n'+blocks[i][blocks[i].index(marker):]
    entries=[ROLE+" "+DETAIL+" [Methods and study scope](bamscale/PAPERS.md)",
             QUAL+" [Scientific comparisons](bamscale/PAPERS.md)",ACTION+" [Original runtime](bamscale/ORIGINAL.md)"]
    return "\n\n".join(blocks[:2]+entries+blocks[2:]).encode()


def transition(study=None,preflight=False):
    before,papers,tools,summary,ledger,registry=load_base()
    tool,use=update_records(papers,tools,summary,ledger,registry)
    unchanged(before,papers,tools,ledger,registry)
    hand=handover(before[HANDOVER])
    if preflight:return dict(previous_catalog=BASE,counts=totals(),unrelated_records_unchanged=True,
                              qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0,
                              status="PREFLIGHT_ONLY",scientific_evidence_admitted=False,writes=0)
    scope=verify_evidence(study)
    scope.update(status="PASS",previous_catalog=BASE,counts=totals(),applied_papers=[PAPER],new_observations=0,
                 native_commands=NATIVE,upstream_commands=UPSTREAM,public_commands=NATIVE+UPSTREAM,
                 previous_status="missing",implementation_status=STATUS,qualified_family_credit=1,
                 new_native_family_credit=1,new_upstream_family_credit=0,implementation_scope=DETAIL,required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={path:encode(x) for path,x in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=hand
    group=(tool,{PAPER:{"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"],"sha256":PARAGRAPH}}})
    notice=("BAMscale strand-specific END-seq coverage in P011",HEADLINE,ROLE+" "+DETAIL+" "+QUAL,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[group],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",help="Full immutable commit holding the code and comparison receipts")
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preflight",action="store_true",help="Verify predecessor and count delta in memory")
    mode.add_argument("--plan",action="store_true",help="Verify evidence and render the migration in memory")
    mode.add_argument("--apply",action="store_true",help="Apply a verified migration to the selected predecessor")
    mode.add_argument("--check",action="store_true",help="Verify every emitted file and all manifest hashes")
    a=parser.parse_args()
    if a.preflight:result=transition(preflight=True)
    else:
        before,after=transition(a.study)
        if not a.plan:update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
        result=dict(counts=totals(),evidence=a.study,paths=sorted(after),applied=a.apply)
    print(json.dumps(result,sort_keys=True))
