"""Apply source-qualified biobambam observations and the verified edition-2 operations to the fixed study corpus."""
import argparse
from collections import Counter
import hashlib
import json

import dupradar_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "1a15960bcc6d00ac766f5bc652a608c27a44feff"
STUDY = "bf7dc5d7c5c95db18107ff1630c7940c933c76e5"
TOOL, LITERAL = "biobambam2", "biobambam"
DIR = "docs/literature/biobambam2/"
REGISTRY, SCOPE, ROLES = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/Biobambam2Cli.java"
GUIDE, NOTICE = "literature/biobambam2/PAPERS.md", "biobambam2-notice"
NATIVE = ["biobambam2 clip"]
UPSTREAM = ["biobambam2 " + x for x in ("find-original", "clip-original", "mark-original", "reset-original",
                                       "auxmerge-original", "capture-pairs")]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
DETAIL = ("Java applies the original as/a3 adapter length tags, retaining sequence and qualities in qs/qq. "
          "The original binaries find adapter marks, clip, mark PCR duplicates and recover alignment tags. "
          "A paired-read workflow connects the tested programs with BWA-MEM.")
NOTES = {
    "P056": "The authors used biobambam2 2.0.79 for adapter clipping and PCR duplicate marking of mouse paired hybrid-capture reads aligned to GRCm38.",
    "P082": "Human Strand-seq duplicates were marked with biobambam. Code availability specifies biobambam2 2.0.76. The paper used MAPQ ≥10 and excluded duplicate reads from its downstream analysis.",
    "P146": "Human whole-exome PCR duplicates were marked with biobambam, edition unspecified. Picard 1.131 calculated duplicate statistics. This literal has no edition-specific implementation credit."
}
PINS = {"P056": "5cd3a47a6c961938591425cbc3485938aa1df1b9667fac154c20104867a65b8e",
        "P082": "2fe98c71fa6dc25d87e2d6e38423825514676d3802b134dfaf39d336a7d6adf4",
        "P146": "b44ee95016e783df90e009ac970308689a6d75391f137d9e38f8a5ba15f2e742"}
ACTION = ("Use find-tagged BAMs for native clipping and paired, appropriately sorted reads with matching references "
          "for the original stages. Inspect WARNINGS.md for short remainders, old tags and nonreportable outcomes. "
          "SKIP3 identifies missing prerequisites; FAIL2 identifies invalid data or a failed executable.")


def totals():
    old = previous.totals()
    increments = dict(scoped_families=1, native=1, missing_labels=-1, named_labels=1, provider_definitions=1,
                      observations=2, reviewed_uses=2)
    return dict(old, **{key: old[key] + delta for key, delta in increments.items()})


def update_paper(paper, ledger, tool_id, role):
    pid = paper["paper_id"]
    loc = role["primary"]
    require(role["doi"] == paper["doi"] and role["pmcid"] == paper["pmcid"] and loc["sha256"] == PINS[pid],
            "Source or paper identity changed: " + pid)
    uses = [r for r in paper["tools"] if r["tool_id"] == tool_id]
    reviews = [r for r in ledger["reviews"] if r["pmcid"] == paper["pmcid"] and r["tool_id"] == tool_id]
    if pid == "P056":
        use, = uses
        review, = reviews
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == loc["sha256"],
                "Original mouse study locator changed")
    else:
        require(not uses and not reviews, "Unexpected prior use: " + pid)
        common = dict(tool_id=tool_id, matched_text=loc["matched_text"], evidence_section=loc["section"],
                      evidence_paragraph_index=loc["paragraph_index"], evidence_paragraph_sha256=loc["sha256"],
                      evidence_locator=paper["fulltext_url"] + " (section: " + loc["section"] + ")",
                      analysis_role="Duplicate marking of Strand-seq reads" if pid == "P082" else
                                    "PCR duplicate marking in human whole-exome alignments")
        use = dict(common, tool=tool_id, extraction_score=None, usage_context="analysis-method-description",
                   evidence_selection="individually-reviewed-paragraph", version_reported_near_name=None,
                   review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open")
        review = dict(common, pmcid=paper["pmcid"], doi=paper["doi"], version_reported=role["version"])
        paper["tools"].append(use)
        ledger["reviews"].append(review)
    for row in (use,review):
        row.update(use_summary=role["role"], implementation_scope_note=NOTES[pid],
                   source_role_qualification=dict(method_review=ROLES, source_method=use["analysis_role"],
                                                  edition_2_confirmed=role["edition_2_confirmed"]))
    return {"use_summary": role["role"], "primary": loc}

def transition(study):
    paths = [*META, SUMS, HANDOVER, previous.REGISTRY]
    before = {path: raw_git(BASE,path) for path in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[path]) for path in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == previous.totals(), "Predecessor totals changed")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    scope, roles = evidence(study)
    old, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(old["papers"] == ["P056"] and old["implementation_status"] == provider["current_coverage"] == "missing" and
            not any(t["id"] == LITERAL for t in tools + registry), "Predecessor family attribution changed")
    ambiguous = dict(id=LITERAL, name=LITERAL, pattern=r"(?<![A-Za-z0-9_])biobambam(?![A-Za-z0-9_])",
                     role="PCR duplicate marking with an unspecified biobambam edition", current_coverage="method-overlap",
                     existing_source=ENTRY, coverage_note=NOTES["P146"])
    registry.append(ambiguous)
    literal = dict(ambiguous, paper_count=1, papers=["P146"], implementation_status="method-overlap",
                   implementation_source=ENTRY, implementation_scope=NOTES["P146"], validation_note=NOTES["P146"],
                   source_role_qualification=ROLES, source_roles_reviewed=1, public_commands=[],
                   new_scoped_integration_credit=0, current_documentation="docs/"+GUIDE)
    tools.append(literal)
    groups = {TOOL:{},LITERAL:{}}
    for p in papers:
        pid = p["paper_id"]
        if pid not in NOTES:
            continue
        tid = LITERAL if pid == "P146" else TOOL
        if pid == "P146":
            picard, = [u for u in p["tools"] if u["tool_id"] == "picard"]
            require("duplicate statistics" in picard["use_summary"].lower(), "Existing Picard statistics attribution changed")
        groups[tid][pid] = update_paper(p,ledger,tid,roles["papers"][pid])
    for row in (old,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    old.update(provider, implementation_status=STATUS, implementation_scope=DETAIL, implementation_source=ENTRY,
               validation_note=ACTION, study_validation_note=scope["study_qualification"], current_qualification=SCOPE,
               current_documentation="docs/"+GUIDE, public_commands=PUBLIC,native_commands=NATIVE,upstream_commands=UPSTREAM,
               public_CLI_available=True, project_adapter_available=True, global_CLI_dispatch_available=True,
               source_role_qualification=ROLES,source_roles_reviewed=2,papers=["P056","P082"],paper_count=2,
               paper_role_coverage={pid:NOTES[pid] for pid in groups[TOOL]}, new_scoped_integration_credit=1,
               new_native_family_credit=1,new_upstream_family_credit=0)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,biobambam2_scope=SCOPE,implementation_status_counts=dict(counts),
                   distinct_named_tools=n["named_labels"],paper_tool_observations=n["observations"],
                   reviewed_tool_uses=n["reviewed_uses"])
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                  including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    fix = reconcile_named_coverage(tools, registry)
    require(not any(fix["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry) == n,
            "Catalog transition failed complete-population checks")
    target_ids = {TOOL,LITERAL}
    def others(rows,field):
        return [r for r in rows if r[field] not in target_ids]
    require(others(tools,"id") == others(json.loads(before[META[1]]),"id") and
            others(registry,"id") == others(json.loads(before[previous.REGISTRY]),"id") and
            others(ledger["reviews"],"tool_id") == others(json.loads(before[META[7]])["reviews"],"tool_id"),
            "Unrelated inventory, provider or review changed")
    def omit_new_roles(rows):
        return [dict(p,tools=others(p["tools"],"tool_id")) for p in rows]
    require(omit_new_roles(papers) == omit_new_roles(json.loads(before[META[0]])), "Unrelated paper use changed")
    scope.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=["P056","P082"],
                 new_observations=2,newly_reviewed_paper_uses=[["P082",TOOL],["P146",LITERAL]],direct_uses=2,
                 family_direct_uses=3,edition_unresolved=["P146"],literal_status="method-overlap",literal_family_credit=0,
                 implementation_scope=DETAIL,required_actions=ACTION,covered_families=[TOOL],qualified_family_credit=1,
                 new_native_family_credit=1,new_upstream_family_credit=0,paper_notes=NOTES,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after = {path:encode(value) for path,value in zip([*META[:3],META[7],SCOPE,REGISTRY],
                                                     [papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER] = handover(before[HANDOVER],scope["study_qualification"])
    headline = "250 papers · 601 named tools · 412 validated families (162 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 167 missing labels"
    notice = ("biobambam adapter clipping and PCR duplicate marking",headline,DETAIL+" "+scope["study_qualification"],
              ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(old,groups[TOOL]),(literal,groups[LITERAL])],None,notice))
    update_checksums(before,after)
    return before,after


def handover(raw, qualification):
    blocks = raw.decode().split("\n\n")
    for old,new in [("**411 tool families**","**412 tool families**"),("161 native","162 native"),
                    ("3,075 cataloged","3,077 cataloged"),("600 named tools","601 named tools"),
                    ("168 missing labels","167 missing labels"),("dupradar/REGISTRY.json","biobambam2/REGISTRY.json"),
                    ("The catalog covers **250 papers**", "The October 23, 2023–October 23, 2026 search window covers **250 papers**")]:
        require(blocks[1].count(old)==1, "Predecessor handover changed at "+old)
        blocks[1] = blocks[1].replace(old,new)
    i = next(i for i,v in enumerate(blocks) if v.startswith("**Next feasible priority is biobambam2"))
    gated = blocks[i][blocks[i].index("BCLConvert (three studies)"):]
    blocks[i] = ("**Next feasible priority is HMMRATAC in P023.** The study used MACS3 3.0.3 hmmratac "
                 "to call peaks in human RPE1 and Jurkat ATAC-seq. Qualify the MACS3 HMM caller on paired "
                 "fragment data, preserving the paper's software identity. " + gated)
    additions = [DETAIL+" [Commands and paper attributions](biobambam2/PAPERS.md)",
                 qualification+" Picard 1.131 calculated duplicate statistics in P146. [Analysis limits](biobambam2/PAPERS.md)",
                 ACTION+" [Native clipping](biobambam2/NATIVE.md) · [Original executables](biobambam2/ORIGINAL.md)"]
    return "\n\n".join(blocks[:2]+additions+blocks[2:]).encode()


def evidence(study):
    require(study and len(study)==40,"Supply the immutable final package and science commit")
    hashes = {}
    def read(name):
        data = raw_git(study,DIR+name)
        hashes[name] = hashlib.sha256(data).hexdigest()
        return json.loads(data) if name.endswith(".json") else data
    roles = read("SOURCE-ROLES.json")
    require(roles["status"]=="PASS" and roles["frozen_papers"]==250 and roles["direct_uses"]==2 and
            roles["family_direct_uses"]==3 and roles["edition_unresolved"]==["P146"] and
            {pid:r["primary"]["sha256"] for pid,r in roles["papers"].items()}==PINS and
            {pid:r["version"] for pid,r in roles["papers"].items()}=={"P056":"2.0.79","P082":"2.0.76","P146":None},
            "Source roles or historical releases changed")
    for pid,r in roles["papers"].items():
        require(r["edition_2_confirmed"] is (pid != "P146"), "Edition uncertainty changed")
    require(any(p["section"]=="Code availability" and p["matched_text"]=="biobambam2" and
                p["sha256"]=="ca44d238ba149b628e05398ce1a466404ae438b1e859861e914d481d3a0e16b9"
                for p in roles["papers"]["P082"]["paragraphs"]), "P082 lacks corroborating version provenance")
    build = read("BUILD-FINAL.json")
    jar = build["jar_sha256"]
    require(build["status"]=="PASS" and len(jar)==64, "Final build unverified")
    for path,digest in build["source_sha256_lf"].items():
        require(hashlib.sha256(raw_git(study,path).replace(b"\r\n",b"\n")).hexdigest()==digest, "Source mismatch: "+path)
    native = read("NATIVE-COMPARISON.json")
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and native["release"]=="2.0.79" and
            native["source_commit"]=="573881d07528c8710b73cd773d0a3253efda1c4a", "Native release or scientific package changed")
    require(native["synthetic_control"]["records"] == 411 and native["final_verifier_exit_code"] == 0 and
            native["private_measured_software_check"] == "PASS" and
            native["verifier_sha256"] == hashlib.sha256(raw_git(study, "tools/literature/biobambam2/qualify_native.py")).hexdigest(),
            "Synthetic record equivalence or the private measured pass status is missing")
    installer = read("ORIGINAL-INSTALLER.json")
    installed = {row["version"] for row in installer["restored"]}
    require(installer["status"] == "PASS" and installed == {"2.0.76","2.0.79"}, "Original releases unavailable")
    archives = read("ORIGINAL-REFERENCES.json")["verified_archives"]
    require(len(archives)==4 and {(o["version"],o["role"]) for o in archives} ==
            {(v,r) for v in installed for r in ("runtime","source")} and all(o["full_gcs_readback"] and
            o["bytes"]>0 and str(o["generation"]).isdigit() and len(o["sha256"])==64 for o in archives),
            "Source and runtime archives lack complete restoration checks")
    original = read("ORIGINAL-FINAL.json")
    required_cases = {"find","clip","find-clip","reset","hg-auxmerge","altai-auxmerge","markers-2.0.79",
                      "markers-2.0.76","sort-mark","chain","rediscover-2.0.76","rediscover-2.0.79"}
    require(original["status"]=="PASS" and original["jar_sha256"]==jar and
            required_cases.issubset(original["scientific"]), "Final upstream executions are incomplete")
    for case, code in {"absent":3,"unranked":2,"unsupported-edition-mode":2,"missing-executable":3,
                       "wrong-version":3,"truncated-bam":2}.items():
        require(original["diagnostics"][case]["code"]==code,"Original failure contract changed: "+case)
    for version in installed:
        case = original["scientific"]["rediscover-" + version]
        require(case["indexed_reference_statistics_match"] and len(case["original_bai_indexed_queries"])==4,
                "Original duplicate identities or BAI checks changed: "+version)
    strand = read("STUDY-STRANDSEQ.json")
    require(strand["status"]=="PASS" and strand["jar_sha256"]==jar and strand["original_version"]=="2.0.76" and
            strand["P082_patient_replay"] is False and strand["package_standard_or_auxiliary_mismatches"]==0 and
            strand["requested_packaged_index"] and len(strand["indexed_intervals"])==3,
            "Public cell-line Strand-seq comparison or patient-level attribution changed")
    paper_filter = strand["records"]
    require(paper_filter["MAPQ10_nonduplicate_in_archive_all_alignments"] ==
            paper_filter["MAPQ10_nonduplicate_in_replay_all_alignments"] == 616826 and
            paper_filter["MAPQ10_primary_mapped_nonduplicate_in_archive"] ==
            paper_filter["MAPQ10_primary_mapped_nonduplicate_in_replay"] == 616552,
            "Paper-defined MAPQ ≥10/nonduplicate filter or separate mapped-primary sensitivity changed")
    strand_refs = read("STUDY-STRANDSEQ-REFERENCES.json")
    require(strand_refs["complete_generation_readback"] and len(strand_refs["sha256"])==64,
            "Public cell-line source restoration failed")
    measured = read("STUDY-FINAL-COMPARISON.json")
    require(measured["status"]=="PASS" and measured["run"]=="ERR3524874" and measured["jar_sha256"]==jar
            and measured["source_comparison"] and measured["package_comparisons"],"Published P056 mouse sample verification failed")
    counts = measured["source_comparison"]["counts"]
    require(counts["records"]==206976 and counts["records_tagged"]==184 and counts["records_trimmed"]==134 and
            counts["bases_trimmed"]==756 and counts["trimmed_records_supported_by_archived_3prime_softclip"]==134,
            "Measured clipping, evidence of the archived soft clips or cohort size changed")
    for method in ("original_tagged","original_clipped","native_clipped","original_marked","original_sorted"):
        r = measured["package_comparisons"][method]
        require(r["records"]==counts["records"] and r["fields_mismatched"]==r["auxiliary_fields_mismatched"]==0,
                "Measured study replay or field comparison differs: "+method)
    differences = measured["source_comparison"]["duplicate_flags"]
    require(differences.get("marked_in_archive__clear_in_replay")==424,
            "Historical panel duplicate discrepancies must remain visible")
    controls = [read("CAPTURE-"+key.upper()+"-CONTROL.json") for key in ("raw","tagged")]
    require([r["stage"] for r in controls]==["raw","tagged"] and all(r["status"]=="PASS" and
            r["jar_sha256"]==jar and r["record_body"]["rows"]==108 and r["indexed_interval"]["rows"]==22
            and r["metrics.txt"] and r["sort-metrics.txt"] for r in controls) and
            controls[0]["record_body"]==controls[1]["record_body"], "Raw and pre-tagged capture controls differ")
    capture = read("CAPTURE-COMPARISON.json")
    require(capture["status"]=="PASS" and capture["jar_sha256"]==jar,"Capture workflow failed independent comparison")
    require(capture["stage"] == "raw" and capture["interval"] == "18:34000000-36000000" and
            capture["record_body"] == {"rows":207024,"sha256":"0cb3584f0977a9ed39cc57186dd0280691fd340123f35b132ee13f1f28446255"} and
            capture["indexed_interval"] == {"rows":206921,"sha256":"ecef11e836005024b6e1285eda9b7098da82d06e4d7bc7ce2ef4c3f01a4b2431"} and
            capture["source_sha256"] == "e07d867018c11f9cc6c7a21103917cb211b1ccfd1d5fd26bbec8d5adea36e924" and
            capture["deposited_sha256"] == "40548b0dce225c13251307135337dd2533c30dfd9c0328534e547decdd259dfc",
            "The whole-reference capture panel, full record body, or indexed interval differs")
    steps = {r["stage"]:r for r in capture["stages"]}
    require(set(steps)=={"input","after_clipping","marked"} and int(steps["marked"]["primary"])==206976 and
            int(steps["after_clipping"]["qs_tagged"])==134 and int(steps["marked"]["records"])==207024,
            "Primary or clipped counts across the full-reference workflow changed")
    deposited = capture["deposited_primary_comparison"]
    require(deposited["deposited_primary"] == deposited["matched_mates"] == 206976 and
            deposited["only_in_deposit"] == deposited["only_in_rebuild"] == 0, "Different primary mate identities")
    agreement = deposited["agreements_among_matched"]
    require(agreement == {"original_sequence":206976,"original_quality":206976,"mapped":206976,
            "locus_strand_cigar":206916,"mapq":206956,"NM":206973,"adapter_as":206976,"adapter_a3":206976,
            "duplicate":206530} and deposited["duplicate_cross_tabulation"] == {
            "deposited_0_rebuilt_0":155370,"deposited_1_rebuilt_1":51160,"deposited_1_rebuilt_0":424,
            "deposited_0_rebuilt_1":22}, "Historical primary-mate discrepancies changed")
    for file in ("metrics.txt","sort-metrics.txt"):
        require(capture[file]["table_and_histogram_sha256"] == "929af764758c62c187d17e3af965951c08636f70a04a829e1ef5cef1dbe79d83" and
                capture[file]["libraries"][0]["READ_PAIRS_EXAMINED"] == "103488", "Original duplicate metrics or histogram changed")
    census = read("ARCHIVE-CENSUS.json")
    require(census["status"]=="PASS" and census["project"]=="PRJEB26559" and census["runs"]==404 and
            census["species"]=={"Mus musculus":404} and
            all(census["per_run_program_versions"][program+" 2.0.79"]==404
                for program in ("bamadapterfind","bamadapterclip","bam12auxmerge","bamstreamingmarkduplicates")),
            "Historical P056 archive program census changed")
    archive = read("ARCHIVE-REFERENCES.json")
    require(archive["status"]=="PASS" and archive["members_verified"]==811 and
            all(r["complete_generation_readback"] and len(r["sha256"])==64 for r in archive["references"]),
            "Archived original program headers or accession metadata unavailable")
    study_refs = read("STUDY-REFERENCES.json")
    require(study_refs["complete_generation_readback"] and len(study_refs["verified_members"])==5 and
            study_refs["exact_object"].rsplit("#",1)[-1].isdigit(), "Study input restoration incomplete")
    sources = read("GENOME-SOURCE.json")
    genome = read("GENOME-REFERENCES.json")
    genome_receipt = genome["genome_receipt"]
    require(sources["status"] == genome["status"] == genome_receipt["status"] == "PASS" and
            genome_receipt["reference_sequences"]==66 and genome_receipt["bases"]==2730871774 and
            genome_receipt["same_sequence_order"] and genome["alignment_program"]==genome_receipt["bwa"]=="0.7.17-r1188",
            "GRCm38 source, sequence dictionary or historical BWA release differs")
    source_name = "Mus_musculus.GRCm38.68.dna.toplevel.fa"
    emitted = {r["name"]:r for r in genome_receipt["files"]}
    archived = {r["file"]:r for r in genome["references"]}
    expected_files = {source_name+".gz",source_name+".fai"} | {"genome"+ext for ext in (".amb",".ann",".bwt",".pac",".sa")}
    require(set(archived)==expected_files and len(archived)==len(genome["references"]) and
            set(emitted)==expected_files|{source_name} and sum(r["bytes"] for r in archived.values())==5585031302,
            "GRCm38 reference components are missing, duplicated or differ in total size")
    for name, ref in archived.items():
        generated = emitted[name]
        require(ref["complete_generation_readback"] and ref["bytes"]==generated["bytes"]>0 and
                ref["sha256"]==generated["sha256"] and len(ref["sha256"])==64 and
                str(ref["generation"]).isdigit() and ref["uri"]+"#"+str(ref["generation"]) in ref["restore"],
                "GRCm38 generation-bound readback failed: "+name)
    require(sources["references"]==[archived[source_name+".gz"]], "FASTA source restore and index build receipts differ")
    for name in ("STUDY-SOURCES.json","STUDY-INPUTS.json"):
        read(name)
    for name in ("PAPERS.md","NATIVE.md","ORIGINAL.md","CAPTURE.md"):
        read(name)
    qualification = ("For the P056 mouse panel, direct and packaged runs matched across 207,024 alignments. "
                     "Of 206,976 deposited primary mates, 60 differed in locus, strand or CIGAR and 446 in "
                     "duplicate status. On a public human cell line, the P082 MAPQ ≥10 and nonduplicate rule "
                     "retained 616,826 alignments with the original 2.0.76 marker. P146 reports biobambam "
                     "without an edition and receives no v2 execution credit.")
    return dict(evidence_commit=study, evidence_sha256=hashes, package_sha256=jar, public_commands=PUBLIC,
                native_commands=NATIVE,upstream_commands=UPSTREAM,study_qualification=qualification), roles


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",default=STUDY,help="Immutable published package and study commit")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--apply",action="store_true")
    mode.add_argument("--plan",action="store_true")
    args = parser.parse_args()
    before,after = transition(args.study)
    if not args.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
