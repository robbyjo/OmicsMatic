"""Verify the 250-paper mosdepth census and qualify the coverage operation against three original releases."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import vardict_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "39fa2b4fd14e25f994b4fa6209d822d564a52cc3"
DIR = "docs/literature/mosdepth/"
REGISTRY, SOURCE, GUIDE = DIR+"REGISTRY.json", DIR+"SOURCE-ROLES.json", "literature/mosdepth/STUDIES.md"
NOTICE = "mosdepth-three-release-coverage-notice"
ENTRY = "src/main/java/org/jlinalg/cli/MosdepthCoverage.java"
JAR = "fd73e876a37c17e1b4acfcbccbb09a56c4135c0528e579ce65ce3a2b842a2e4c"
COVER = ("Native Java calculates per-base alignments' coverage, region and fixed-window means or medians, and BED threshold counts "
         "for the qualified options in mosdepth 0.3.3, 0.3.5 and 0.3.11. The project writes BGZF and CSI for supported tracks.")
ACTION = ("Supply coordinate-sorted indexed alignments and the matching FASTA for CRAM. Use the original for unsupported "
          "operations, including quantization. P036's cohort mask and P216's matched normalization are separate analyses.")
PENDING = "The complete source workflow requires separate implementation and validation."
NEW = {"moscovery":("MosCoverY","Mosaic loss of Y estimation from matched exon coverage"),
       "matchit":("MatchIt","Propensity-score and covariate matching")}
NAMES = {"mosdepth":r"\bmosdepth\b","moscovery":r"\bMosCoverY\b|\bmLOY_Exomes\b","matchit":r"\bMatchIt\b"}
ROLES = {
    "mosdepth":{
        "P036":(56,"0.3.5","The P036 DuplexPipe module used mosdepth 0.3.5 with a target BED and per-base output. A later Python step selected high-coverage cohort intervals before calling."),
        "P214":(9,"0.3.11","Table S5 specifies mosdepth 0.3.11 with 500-base median windows and no per-base output on haplotagged HiFi BAMs. Table S4 separately reports sample mean genome coverage."),
        "P216":(16,"0.3.3","MosCoverY v1 specifies mosdepth 0.3.3 for median depth in matched chrY and autosomal exons from indexed alignments. Its R script performs subsequent normalization.")},
    "moscovery":{"P216":(31,"v1","The authors’ MosCoverY workflow used capture-kit-specific matched exon sets and normalized chrY coverage to estimate mosaic Y loss from sequencing. The linked software archive identifies release v1.")},
    "matchit":{"P216":(15,None,"MatchIt matched autosomal exons to selected chrY exons on GC content and length by propensity score. The released nearest-neighbour call requests up to 100 controls per Y exon.")},
    "biostrings":{"P216":(15,None,"The released exon-selection workflow calculated GC fraction using Biostrings subseq and letterFrequency before matching on GC and exon length.")}}
SOURCES = {
    ("mosdepth","P036"):("P036/module",(54,55,56)),("mosdepth","P214"):("P214/mmc2.xlsx",(9,27)),
    ("mosdepth","P216"):("scripts/3_run_mosdepth.sh ",(15,16,31,65)),
    ("moscovery","P216"):("README.md",(15,16,31,65)),("matchit","P216"):("scripts/2_match_autosomal_exons.R",(15,)),
    ("biostrings","P216"):("scripts/2_match_autosomal_exons.R",(15,))}
digest = prior.digest


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def totals():
    old=prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,native=old["native"]+1,
                named_labels=old["named_labels"]+2,provider_definitions=old["provider_definitions"]+2,
                observations=old["observations"]+3,reviewed_uses=old["reviewed_uses"]+3,missing_labels=old["missing_labels"]+1)


def read(name):
    return json.loads((ROOT/DIR/(name+".json")).read_bytes())


def qualify():
    b,o,m,p = [read(k) for k in ("BUILD","ORIGINAL-COMPARISON","RANDOM-COMPARISON","P216-PANEL-COMPARISON")]
    require(all(j["jar_sha256"]==JAR for j in (b,o,m,p)),"Qualification receipts have different package digests")
    require(sum(b["passing_tests"].values())==19 and b["failures"]==b["skipped"]==0 and len(b["controls"])==10,
            "Build or packaged detection controls incomplete")
    for file,expected in b["sha256_sources"].items():
        require(digest((ROOT/file).read_bytes())==expected,"Build source changed: "+file)
    versions={"0.3.3","0.3.5","0.3.11"}
    require(set(o["per_release"])==versions and o["paired_cases"]==33 and o["compared_tables"]==70 and
            o["source_table_lines"]==1230 and o["all_expected_tables_exact"] and o["controls_with_warnings"]==0,
            "Released source-output comparisons incomplete")
    rows=[run for cases in o["per_release"].values() for case in cases.values() for run in case["tables"].values()]
    require(len(rows)==70 and all(run["decompressed_bytes_equal"] and run["different_ordered_lines"]==0 for run in rows),
            "One or more source tables differed")
    mixed=[track for rel in m["versions"].values() for mode in rel["profiles"].values() for track in mode.values()]
    require(set(m["versions"])==versions and sum(t["rows"] for t in mixed)==46958 and
            sum(t["native_htslib_queries_matched_to_source_rows"] for t in mixed)==176 and
            sum(t["upstream_index_threshold_header_errors"] for t in mixed)==18 and
            sum(len(t["upstream_index_vs_bed_scan_differences"]) for t in mixed)==6,
            "Generated mixed-alignment coverage or index discrepancy census changed")
    require(p["compared_median_regions"]==101 and p["ordered_coordinates_and_all_medians_exact"] and
            p["original_normalized_outputs_byte_equal_and_finite"] and not p["raw_study_participant_replay"] and
            p["p214_settings_on_independent_slice"]["compared_rows"]==114455 and
            p["p214_settings_on_independent_slice"]["all_decompressed_rows_equal"],"Original study-input calibration failed")
    up,stud = read("REFERENCE-GCS"),read("P216-REFERENCES-GCS")
    files=[*up["original_public_files"].values(),*stud["files"].values(),*stud["journal_reference_tables"].values()]
    require(len(files)==31 and all(q["generation"] and q["full_generation_readback_verified"] for q in files),
            "Incomplete public references")
    for guide in ("STUDIES.md","WORKFLOW.md","ORIGINAL.md","RUNTIME.md"):
        require((ROOT/DIR/guide).is_file(),"Missing guide: "+guide)


def audit(cache,papers):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    evidence=read("STUDY-SOURCES")
    must=evidence["P214"]["published_summary_comparison"]
    design=evidence["P216"]
    require(must["supplemental_records"]==191 and must["table_3_rows_checked"]==6 and
            must["all_mean_and_sample_sd_at_published_precision_match"] and design["matched_bed_rows"]==17204 and
            design["journal_reference_panels"]["S1"]["all_tagged_coordinates_groups_and_row_order_equal"] and
            design["mosdepth_requirement"]=="0.3.3","Study reference/source integrity check failed")
    patterns={k:re.compile(v,re.I) for k,v in NAMES.items()}
    corpus={k:[] for k in patterns}
    roles={k:{} for k in ROLES}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(raw)==paper["xml_sha256"],"Frozen XML differs: "+pid)
        doc=ET.fromstring(raw)
        full=words(doc)
        for k,p in patterns.items():
            if p.search(full):
                corpus[k].append(pid)
        if pid not in ROLES["mosdepth"]:
            continue
        body={r["paragraph_index"]:r for r in paragraphs(doc)}
        for k,by_paper in ROLES.items():
            if pid not in by_paper:
                continue
            i,edition,summary=by_paper[pid]
            source,indices=SOURCES[k,pid]
            anchors={n:dict(paragraph_index=n,section=body[n]["section"],paragraph_sha256=digest(body[n]["text"].encode()))
                     for n in indices}
            if k=="biostrings":
                name="Biostrings"
            else:
                match=patterns[k].search(body[i]["match_text"])
                require(match is not None,"Frozen primary study attribution differs")
                name=match.group()
            link=evidence["sources"][source]
            roles[k][pid]=dict(primary=dict(anchors[i],matched_text=name),supporting=list(anchors.values()),
                use_summary=summary,version_reported=edition,doi=paper["doi"],pmcid=paper["pmcid"],
                source=dict(file=source,url=link["url"],sha256=link["sha256"]))
    for k,hits in corpus.items():
        require(set(hits)==set(ROLES[k]),"Additional literal uses need review: "+k+" "+str(hits))
    return dict(exact_frozen_xmls_verified=len(papers),full_document_patterns=NAMES,matching_documents=corpus,roles=roles,
                source_manifest_sha256=digest((ROOT/DIR/"STUDY-SOURCES.json").read_bytes()),qualified_jar_sha256=JAR)


def handover(data):
    title,header,body=data.decode().split("\n\n",2)
    old,new=prior.totals(),totals()
    for fmt,key in (("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} named tools","named_labels"),
                    ("All {:,} cataloged","observations"),("{} missing labels","missing_labels")):
        term=fmt.format(old[key])
        require(header.count(term)==1,"Existing handover page totals changed")
        header=header.replace(term,fmt.format(new[key]))
    header=header.replace(prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))
    blocks=body.split("\n\n")
    i,=[j for j,b in enumerate(blocks) if b.startswith("mosdepth now has three documented study uses.")]
    blocks[i]=("Native mosdepth now computes region means, medians, per-base tracks and thresholds across three study "
        "editions. Original comparisons cover 70 tables. A separate public HG002 calibration matched 101 P216 exon medians, "
        "the authors’ normalization and 114,455 P214-style windows. Original CSI queries gave threshold-header and "
        "fixed-window boundary discrepancies, documented independently of the matching rows. Full P036 coverage tracks, "
        "P214 haplotagged alignments and P216 cohort CRAMs remain unavailable in the public study deposits. "
        "[Coverage](mosdepth/WORKFLOW.md) · [Study controls and access](mosdepth/STUDIES.md)")
    return "\n\n".join((title,header,*blocks)).encode()


def transition(cache):
    before={k:baseline(k) for k in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    keys=[*META[:3],META[7]]
    papers,inventory,summary,ledger,registry=[json.loads(before[k]) for k in [*keys,prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Invalid predecessor")
    qualify()
    census=audit(cache,papers)
    groups=[]
    for key,by_paper in census["roles"].items():
        if key in NEW:
            name,role=NEW[key]
            require(key not in {r["id"] for r in registry} and not any(r["name"].casefold()==name.casefold() for r in registry),
                    "Previous alias/provider found: "+key)
            definition=dict(id=key,name=name,pattern=NAMES[key],role=role,current_coverage="missing",existing_source=None,
                            coverage_note=PENDING)
            item=dict(definition,implementation_status="missing",implementation_source=None,implementation_scope=PENDING,
                      validation_note=PENDING,source_role_qualification=SOURCE,papers=[],paper_count=0)
            registry.append(definition)
            inventory.append(item)
        else:
            item,=[r for r in inventory if r["id"]==key]
            definition,=[r for r in registry if r["id"]==key]
            name,role=definition["name"],definition["role"]
        if key=="mosdepth":
            require(item["implementation_status"]==definition["current_coverage"]=="missing" and set(item["papers"])==set(by_paper),
                    "Previous coverage attribution changed")
            definition.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=COVER)
            item.update(definition,implementation_status="native-subset-validated",implementation_source=ENTRY,
                        implementation_scope=COVER,validation_note=ACTION,source_role_qualification=SOURCE,
                        current_documentation=DIR+"WORKFLOW.md",current_qualification=DIR+"ORIGINAL-COMPARISON.json",
                        public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                        new_native_family_credit=1,new_upstream_family_credit=0)
        for pid,r in by_paper.items():
            paper,=[p for p in papers if p["paper_id"]==pid]
            a=r["primary"]
            edition=r["version_reported"]
            fields=dict(analysis_role=role,use_summary=r["use_summary"],matched_text=a["matched_text"],
                        evidence_paragraph_index=a["paragraph_index"],evidence_paragraph_sha256=a["paragraph_sha256"],
                        evidence_section=a["section"],evidence_locator=paper["fulltext_url"]+" ("+a["section"]+")",
                        source_role_qualification=dict(record=SOURCE,attribution="primary article and verified software or study release"),
                        reported_version_locator=r["source"]["url"] if edition else None)
            if key=="mosdepth":
                obs,=[t for t in paper["tools"] if t["tool_id"]==key]
                record,=[t for t in ledger["reviews"] if t["tool_id"]==key and t["pmcid"]==paper["pmcid"]]
                require(obs["evidence_paragraph_sha256"]==record["evidence_paragraph_sha256"]==a["paragraph_sha256"],
                        "Original paper anchor changed")
                fields.update(implementation_scope_note=COVER+" "+ACTION,current_implementation_qualification=DIR+"BUILD.json")
                if pid=="P216":
                    fields["workflow_reported_version"]=edition
                obs.update(fields)
                record.update(fields,version_reported=edition)
            else:
                require(not any(t["tool_id"]==key for t in paper["tools"]) and pid not in item["papers"],"Duplicate study use")
                if key=="biostrings":
                    fields["evidence_section"]+="; released exon matching script"
                    fields["evidence_locator"]=r["source"]["url"]
                fields["implementation_scope_note"]=PENDING if key in NEW else "The study used subseq and letterFrequency in its exon-matching code. A separate comparison is needed for this use."
                paper["tools"].append(dict(tool_id=key,tool=name,usage_context="analysis-method-description",
                    evidence_source_kind="primary-jats-and-released-code",evidence_selection="individually-reviewed-paragraph",
                    version_reported_near_name=None,review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                    **fields))
                ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key,version_reported=edition,**fields))
                item["papers"]=sorted([*item["papers"],pid])
                item["paper_count"]=len(item["papers"])
        groups.append((item,by_paper))
    counts=totals()
    statuses=Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(statuses),mosdepth_source_roles=SOURCE,
                   mosdepth_qualification=DIR+"BUILD.json",paper_tool_observations=counts["observations"],
                   reviewed_tool_uses=counts["reviewed_uses"],distinct_named_tools=len(inventory))
    summary["integration_family_counts"].update(scoped=counts["scoped_families"],native=counts["native"],
                   including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Final counts differ")
    after={k:encode(v) for k,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(census)
    desc=(f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
          f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
          f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice=("mosdepth coverage for three study editions",desc,COVER,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice))
    after[HANDOVER]=handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--apply",action="store_true")
    a=ap.parse_args()
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
