"""Register scE2G power-law model application and the authors' separately released human GWAS benchmark."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import msstats_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import list_item_paragraphs, paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "bedbff7385407c99f6c971f3de260ea52b1d5a36"
DIR = "docs/literature/sce2g/"
REGISTRY, SOURCE = DIR+"REGISTRY.json", DIR+"SOURCE-ROLES.json"
GUIDE, NOTICE = "literature/sce2g/WORKFLOW.md", "sce2g-observational-models-notice"
ENTRY = "src/main/java/org/jlinalg/cli/Sce2gCli.java"
BRIDGE = "src/main/resources/org/jlinalg/omics/sce2g/score_original.py"
TAG = "754ce2af985d201cf1a2e3e692aed09d233a16f1"
BENCH, NAME = "gwas-e2g-benchmarking", "GWAS_E2G_benchmarking"
BENCH_SHA = "c43bee694c6abfa1cf54477fc433ba8e370ded18"
SCORER_NAME = re.compile(r"\bsc[ -]?E2G", re.I)
BENCH_NAME = re.compile(r"GWAS[_-]E2G[_-]benchmarking|18320659|GWAS benchmarking pipeline", re.I)
BODY = [4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,22,23,24,25,26,27,29,30,31,32,33,34,36,37,
        38,39,46,48,49,50,51,52,53,65,66,67,71]
CODE_SHA = "8e8f93f928aee8eb309558d30a6ebb678d7e16cee421d81b237051be1c6656d1"
BENCH_USE = ("The authors evaluated cell-type prediction maps against distal fine-mapped GWAS variants, "
             "using enrichment and recall against a common-variant background. They also evaluated credible-set "
             "gene links, including the intersection of the top two model and PoPS genes.")
BENCH_ROLE = "Evaluation of enhancer–gene maps against fine-mapped human GWAS"
SCOPE = ("Native Java and the pinned original scE2G v1.3 apply the released Multiome and scATAC "
         "power-law models to precomputed observational feature tables, including quantile calibration and the expression filter.")
ACTION = ("Supply complete cell-type tables for calibration. Raw data processing, model training, MegaMap scoring "
          "and the separate GWAS_E2G_benchmarking v1.0 workflow remain outside the qualified operations.")
MISSING = ("The original GWAS evaluation workflow requires a distinct integration and source-equivalent "
           "validation of its genomic overlaps, denominator choices and gene-linking results.")


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def totals():
    old = prior.totals()
    return dict(old, named_labels=old["named_labels"]+1, provider_definitions=old["provider_definitions"]+1,
                observations=old["observations"]+1, reviewed_uses=old["reviewed_uses"]+1,
                scoped_families=old["scoped_families"]+1, native=old["native"]+1)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def anchor(row):
    return {"paragraph_index":row["paragraph_index"],"section":row["section"],"paragraph_sha256":sha(row["text"].encode())}


def sources(cache,papers):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    previous=json.loads(baseline("docs/literature/omics-study-roles/SOURCE-ROLES.json"))["roles"]["sce2g"]
    require(set(previous)=={"P153"},"Prior scE2G source changed")
    roles, all_hits, named_body, matching_lists, benchmark_contexts = {}, {}, {}, {}, {}
    count_lists=0
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(sha(raw)==paper["xml_sha256"],"Frozen full text changed for "+pid)
        doc=ET.fromstring(raw)
        lists=list(list_item_paragraphs(doc))
        count_lists+=len(lists)
        all_paragraphs=[" ".join("".join(n.itertext()).split()) for n in doc.iter("p")]
        hits=[sha(s.encode()) for s in all_paragraphs if SCORER_NAME.search(s) or BENCH_NAME.search(s)]
        if hits: all_hits[pid]=hits
        if pid!="P153":
            require(not hits,"Review additional matching full text: "+pid)
            continue
        body={r["paragraph_index"]:r for r in paragraphs(doc)}
        named_body[pid]=[anchor(r) for r in body.values() if SCORER_NAME.search(r["match_text"])]
        require([r["paragraph_index"] for r in named_body[pid]]==BODY,"Additional scE2G body contexts")
        matching_lists[pid]=[dict(xpath=r["xpath"],section=r["section"],paragraph_sha256=sha(r["text"].encode()))
                             for r in lists if SCORER_NAME.search(r["match_text"])]
        require([r["xpath"] for r in matching_lists[pid]]==[".//body//list-item/p[@id='Par28']",".//body//list-item/p[@id='Par31']"],
                "Run scE2G list-item review again")
        code,=[n for n in doc.iter("notes") if n.findtext("title")=="Code availability"]
        code_text=" ".join("".join(code.find("p").itertext()).split())
        require(sha(code_text.encode())==CODE_SHA and "EngreitzLab/scE2G/tree/v1.3" in code_text and
                "EngreitzLab/GWAS_E2G_benchmarking" in code_text and "10.5281/zenodo.18320659" in code_text,
                "Article code availability or release identity changed")
        bench_hits=[sha(s.encode()) for s in all_paragraphs if BENCH_NAME.search(s)]
        require(len(hits)==71 and bench_hits==["6455f079ea3140676328a578be7b0ae6cafee47cb4461f92cbbc660017580fa4",
                "376c297f9b4172bfe6a9241fdc52286719ac0adbca53e808920ca28c5d23247a",CODE_SHA],
                "Review additional benchmark mentions")
        benchmark_contexts[pid]=dict(methods=anchor(body[62]),author_contributions_sha256=bench_hits[1],
                                      code_availability_sha256=CODE_SHA)
        code_source=dict(section="Code availability",xpath=".//notes[title='Code availability']/p",paragraph_sha256=CODE_SHA)
        role=previous[pid]
        for pointer in [role["primary"],*role["supporting"]]:
            require(anchor(body[pointer["paragraph_index"]])["paragraph_sha256"]==pointer["paragraph_sha256"],
                    "Reviewed P153 paragraphs changed")
        roles["sce2g"]={pid:dict(role,version_reported="1.3",version_source=code_source,
                    release="https://doi.org/10.5281/zenodo.18320555",commit=TAG,
                    paper_thresholds={"multiome":0.177,"atac":0.174},operations_verified=SCOPE)}
        roles[BENCH]={pid:dict(primary=dict(anchor(body[62]),matched_text="GWAS benchmarking pipeline"),
                    supporting=[anchor(body[63]),anchor(body[15])],role=BENCH_ROLE,use_summary=BENCH_USE,
                    version_reported="1.0",version_source=dict(code_source,
                    release_identity="Version on the Zenodo archive identified in Code availability"),
                    doi=paper["doi"],pmcid=paper["pmcid"],release="https://doi.org/10.5281/zenodo.18320659",
                    commit=BENCH_SHA,implementation_status="missing",handover=DIR+"GWAS-BENCHMARK.md")}
    require(set(all_hits)=={"P153"} and len(papers)==250 and count_lists==528,"Incomplete frozen source census")
    return dict(papers_checked=len(papers),list_item_paragraphs=count_lists,scorer_search=SCORER_NAME.pattern,
                benchmark_search=BENCH_NAME.pattern,all_matching_full_xml_paragraph_sha256=all_hits,
                scE2G_body=named_body,scE2G_lists=matching_lists,benchmark_contexts=benchmark_contexts,roles=roles,
                remaining_source_leads=DIR+"P153-CODE-AVAILABILITY.json")


def record(name):
    return json.loads((ROOT/DIR/(name+".json")).read_bytes())


def technical_evidence():
    b=record("BUILD")
    jar=b["jar_sha256"]
    require(re.fullmatch("[0-9a-f]{64}",jar) and b["passing_tests"]=={"org.jlinalg.cli.Sce2gCliTest":8,
            "org.jlinalg.cli.Sce2gOriginalCliTest":2} and b["failures"]==b["skipped"]==0,
            "Incomplete offline suite")
    checks={k:v["exit"] for k,v in b["executable_checks"].items()}
    require(checks=={"top":0,"family":0,"score-help":0,"upstream-help":0,"native-ok":0,"overwrite-refusal":2,
                     "native-missing-input":3,"malformed":2,"unavailable-runtime":3},"Packaged CLI checks changed")
    for path,digest in b["sha256_sources"].items():
        require(sha((ROOT/path).read_bytes())==digest,"Build source hash changed: "+path)
    require(b["sha256_sources"][BRIDGE]==b["sha256_packaged"][BRIDGE.removeprefix("src/main/resources/")],
            "Packaged original bridge changed")
    native,original=record("SOFTWARE-COMPARISON"),record("ORIGINAL-COMPARISON")
    require(native["source_commit"]==TAG and native["jar_sha256"]==original["jar_sha256"]==jar
            and native["source_scorer_sha256"]==original["source_sha256"] and original["version"]=="1.3",
            "Incomplete independent original/native qualification")
    require({(r["model"],r["case"]) for r in native["cases"]}=={(m,c) for m in ("multiome","atac")
                    for c in ("threshold","none","missing-column","grouped","one-row")},
            "Incomplete selection of native software controls")
    for k in native["cases"]:
        require(k["packaged_exit"]==0 and k["rows"]>0 and k["scores"] and
                all(v["max_abs"]<=native["maximum_numeric_tolerance"] and v["finite"]+v["nan"]==k["rows"]
                    for v in k["scores"].values()),"Native score values differ from originals")
    require(set(original["cases"])=={"multiome-default","atac-default","multiome-missing-tpm","atac-grouped",
            "multiome-grouped","atac-threshold","zero-epsilon","negative-epsilon","boolean-tpm"} and
            all(v["rows"]==7 and v["compared_cells"]==7*len(v["fields"]) and v["unequal_finite_or_nonfinite"]==0 and
                v["source_warnings_verified"] and v["original_row_order_and_literal_ids_equal"] for v in original["cases"].values()) and
            original["unmodified_click_rejects_literal_None"],"Original scorer controls do not match")
    for record_name, key in (("P153-ATAC-REFERENCES","atac_reference_files"),("P153-BCELL-REFERENCES","references")):
        references=record(record_name)
        require(references["source_commit"]==TAG and len(references[key])==5 and
                all(r.get("full_generation_readback_verified") and r.get("generation") and r.get("sha256")
                    for r in references[key].values()),"Incomplete released reference readback: "+record_name)
    partition=record("PARTITION-CONTROLS")
    require(partition["jar_sha256"]==jar and partition["rows"]==270011 and set(partition["models"])=={"atac","multiome"}
            and all(row["spill_and_memory_identical"] and row["separate_tables_identical"] and
                    row["raw_probabilities_invariant_to_pooling"] and row["singleton_positive_score_quantile_missing"]
                    and row["externally_sorted_groups"]=={"grouped_disk":2,"grouped_ram":0,"pooled_disk":1}
                    for row in partition["models"].values()),"Incomplete partitioned ranking comparison")
    recovery={k:v["exit_code"] for k,v in original["recovery"].items()}
    require(recovery=={"corrupt-pickle":2,"literal-None":2,"absent-python":3,"absent-source":3,
                       "group-empty":2,"group-spaces":2,"group-na":2,"zero-epsilon-at-zero":2} and
            all(v["results_absent"] and v["action_visible"] for v in original["recovery"].values()),
            "Original scorer recovery control missing")
    return jar


def handover(before):
    title,header,body=before.decode().split("\n\n",2)
    old,new=prior.totals(),totals()
    for a,b in ((f"**{old['scoped_families']} tool families**",f"**{new['scoped_families']} tool families**"),
                (f"{old['native']} native Java families",f"{new['native']} native Java families"),
                (f"All {old['observations']:,} cataloged",f"All {new['observations']:,} cataloged"),
                (f"{old['named_labels']} named tools",f"{new['named_labels']} named tools"),
                (prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))):
        require(header.count(a)==1, "Handover census changed: "+a)
        header=header.replace(a,b)
    old_text="The P153 scE2G GWAS benchmark remains an implementation priority."
    require(body.count(old_text)==1,"Previous handover priority changed")
    body=body.replace(old_text,"P153’s separate GWAS_E2G_benchmarking v1.0 workflow remains an implementation priority. "
          "Start with the authors’ deposited blood-trait comparison tables and reconcile repeated strata before pooling.")
    entry=("scE2G v1.3 now applies its supplied Multiome and scATAC power-law models to observed feature tables in "
           "Java or in the original Python runtime. Supply each cell type’s complete ranking population. P153 also "
           "identifies additional cell-annotation, linking and visualization programs in Code availability. "
           "[Scoring](sce2g/WORKFLOW.md) · [Original runtime](sce2g/ORIGINAL.md) · "
           "[GWAS benchmark](sce2g/GWAS-BENCHMARK.md) · [Additional source leads](sce2g/P153-CODE-AVAILABILITY.json)")
    return "\n\n".join((title,header,entry,body)).encode()


def transition(cache):
    before={n:baseline(n) for n in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    keys=[*META[:3],META[7]]
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*keys,prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    census=sources(cache,papers)
    jar=technical_evidence()
    for path in ("docs/"+GUIDE,DIR+"ORIGINAL.md",DIR+"P153-CODE-AVAILABILITY.json",DIR+"MODEL-VALIDATION.md"):
        require((ROOT/path).is_file(),"Missing documentation: "+path)
    roles=census["roles"]
    item,=[r for r in inventory if r["id"]=="sce2g"]
    definition,=[r for r in registry if r["id"]=="sce2g"]
    require(item["implementation_status"]==definition["current_coverage"]=="missing" and item["papers"]==["P153"]
            and not any(r["id"]==BENCH for r in registry),"Prior implementation scope changed")
    definition.update(current_coverage="native-subset-validated", existing_source=ENTRY,coverage_note=SCOPE)
    item.update(definition, implementation_status=definition["current_coverage"],implementation_source=ENTRY,
        implementation_scope=SCOPE,validation_note=ACTION,current_documentation="docs/"+GUIDE,
        current_qualification=DIR+"SOFTWARE-COMPARISON.json",original_component_qualification=DIR+"ORIGINAL-COMPARISON.json",
        source_role_qualification=SOURCE,public_CLI_available=True,global_CLI_dispatch_available=True,
        new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0,
        original_component_family_credit=0,original_component_commands=["sce2g score-original"])
    paper,=[p for p in papers if p["paper_id"]=="P153"]
    obs,=[r for r in paper["tools"] if r["tool_id"]=="sce2g"]
    review,=[r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="sce2g"]
    for r in (obs,review):
        require(r["evidence_paragraph_sha256"]==roles["sce2g"]["P153"]["primary"]["paragraph_sha256"],"Source anchor changed")
        r.update(implementation_scope_note=SCOPE+" "+ACTION,current_implementation_qualification=DIR+"BUILD.json",
                 source_role_qualification=dict(record=SOURCE,attribution="reviewed primary Methods and Code availability"),
                 reported_version_locator="Code availability; repository tag v1.3")
    obs["version_reported_near_name"]=review["version_reported"]="1.3"
    new_definition=dict(id=BENCH,name=NAME,pattern=r"(?i)GWAS[_-]E2G[_-]benchmarking",role=BENCH_ROLE,
                        current_coverage="missing",existing_source=None,coverage_note=MISSING)
    registry.append(new_definition)
    new_item=dict(new_definition,papers=["P153"],paper_count=1,implementation_status="missing",implementation_source=None,
                  implementation_scope=MISSING,validation_note=MISSING,source_role_qualification=SOURCE)
    inventory.append(new_item)
    primary=roles[BENCH]["P153"]["primary"]
    fields=dict(analysis_role=BENCH_ROLE,use_summary=BENCH_USE,implementation_scope_note=MISSING,
                matched_text=primary["matched_text"],evidence_paragraph_index=primary["paragraph_index"],
                evidence_paragraph_sha256=primary["paragraph_sha256"],evidence_section=primary["section"],
                evidence_locator=f"{paper['fulltext_url']} (Methods, GWAS benchmark; Code availability)",
                source_role_qualification=dict(record=SOURCE,attribution="primary Methods and authors' specific software release"))
    paper["tools"].append(dict(tool_id=BENCH,tool=NAME,usage_context="analysis-method-description",evidence_source_kind="primary-jats",
        evidence_selection="individually-reviewed-paragraph",version_reported_near_name=None,
        reported_version_locator="Code availability links the archived v1.0 release",
        review_status="usage-summary-reviewed; paper-wide-completeness-review-open",**fields))
    ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=BENCH,version_reported="1.0",**fields))
    counts=totals()
    statuses=Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(statuses),sce2g_qualification=DIR+"BUILD.json",
                   paper_tool_observations=counts["observations"],reviewed_tool_uses=counts["reviewed_uses"],distinct_named_tools=len(inventory))
    summary["integration_family_counts"].update(scoped=counts["scoped_families"],native=counts["native"],
        including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Final census differs")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(dict(census,qualified_jar_sha256=jar))
    status=(f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
            f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
            f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice=("scE2G power-law models for supplied human feature tables",status,SCOPE,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,roles["sce2g"]),(new_item,roles[BENCH])],None,notice))
    after[HANDOVER]=handover(before[HANDOVER])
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
