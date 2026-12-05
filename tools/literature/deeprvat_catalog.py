"""Qualify DeepRVAT native gene impairment scores and record source-verified human genetics tools."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import deeprvat_sources as sources
import sccoda_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "dfd30592f8f56978aaeae4e8b90089f78afe82cc"
DIR = "docs/literature/deeprvat/"
REGISTRY, QUAL, SOURCE = [DIR + n for n in ("REGISTRY.json","NATIVE-COMPARISON.json","RELATED-SOURCE-ROLES.json")]
GUIDE = "literature/deeprvat/WORKFLOW.md"
NOTICE = "deeprvat-gene-scores-notice"
ENTRY = "src/main/java/org/jlinalg/cli/DeepRvatNativeModel.java"
SCOPE = ("Native Java computes all thirty pretrained DeepRVAT 1.0.0 models, their source-grouped or individual scores, "
         "and ensemble means from the original padded input tensors. The upstream CPU workflow prepares annotated "
         "genotypes or scores them. Both routes were compared on the complete published simulated example.")
DEFINITIONS = {
    "rareeffect": ("RareEffect",sources.PATTERNS["rareeffect"],"Rare-variant effect estimation and risk prediction"),
    "seak": ("SEAK",sources.PATTERNS["seak"],"Rare-variant score and kernel association tests"),
    "deepripe": ("DeepRiPe",sources.PATTERNS["deepripe"],"RNA-binding protein variant annotations"),
    "phewas-r": ("PheWAS R package",r"(?i)(?:PheWAS\s+(?:R (?:package|library)|v\.?\s*2018-03-12)|R package\s+PheWAS)","Phenotype code mapping and phenome-wide association in R"),
    "bgen-python": ("bgen (Python)",r"(?i)\bbgen(?: Python)? (?:package|library)|\bbgen\s*\(v?1\.6\.1\)","Write gene impairment scores as BGEN pseudovariants"),
    "kipoi-veff2": ("kipoi-veff2",r"(?i)\bkipoi[-_]veff2\b","Run DeepSEA model predictions used as variant annotations"),
}
STATUS = "native-subset-validated"

def totals():
    old = previous.totals()
    return dict(old, named_labels=old["named_labels"]+6, provider_definitions=old["provider_definitions"]+6,
                observations=old["observations"]+12,reviewed_uses=old["reviewed_uses"]+12,scoped_families=old["scoped_families"]+1,
                native=old["native"]+1,missing_labels=old["missing_labels"]+5)

def load(stem):
    return json.loads((ROOT/DIR/(stem+".json")).read_bytes())

def verify_receipts():
    build = load("BUILD")
    jar = build["jar_sha256"]
    require(len(jar)==64 and build["targeted_tests_passed"]=={"org.jlinalg.cli.DeepRvatCliTest":6,
            "org.jlinalg.cli.DeepRvatNativeTest":7,"org.jlinalg.cli.PopsWorkflowNpyTest":134} and build["skipped"]==0 and
            set(build["help_commands"])=={"score","score-native","prepare"}, "Incomplete package qualification")
    require(len(build["recovery_controls"])==6 and all(r["exit"] in (2,3) and r["warning_report_and_terminal"]
            and r["no_scientific_result"] for r in build["recovery_controls"].values()),"Recovery contract differs")
    original, native = load("SCORE-PACKAGED"), load("NATIVE-COMPARISON")
    require(native["status"]=="passed" and jar==native["jar_sha256"]==original["jar_sha256"] and
            native["source_commit"]==original["commit"]=="f0a2e2535e32128b67c97b48b48082e6f344a173" and
            original["release"]=="v1.0.0" and original["bridge_sha256"]==build["bridge_sha256"] and
            native["archive_sha256"]=="ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7","Mismatched release/JAR/weights")
    require(native["original_model_counts_per_reported_repeat"]==[1,11,11]+[1]*27 and native["checked_model_tensors"]==300
            and native["reversed_checkpoints"]==10 and native["torch_state_dict_values_sha256"]==
            "991797fcafdde27064bb89386352d33b685bf9dc6d872ec2bbe4b3439f13c387","Checkpoint or grouping changed")
    for key, rows, chunks in (("standalone_prepare_first32",32,5),("full_author_simulation",1000,65)):
        case=native["cases"][key]
        require(case["measured_inputs"]["samples"]==rows and case["measured_inputs"]["genes"]==269 and
                case["measured_inputs"]["batches"]==chunks and case["both_ordered_axes_identical"] and
                case["input_axes_confirmed_against_both_original_groupings"] and case["source_grouping_warning_in_terminal_and_result"],
                "Incomplete native comparison or missing substantive warning")
        for grouping in ("source","individual"):
            checked=case["native_comparisons"][grouping]
            for field, multiplier in (("scores",30),("mean",1)):
                metric=checked[field]
                require(metric["compared"]==rows*269*multiplier and metric["nonfinite"]==metric["outside_tolerance"]==0 and
                        metric["max_absolute_difference"]<=5e-7,"Original/native values differ outside qualified bounds")
            original_key = {("source",32):"small-source",("individual",32):"small-individual",
                            ("source",1000):"full",("individual",1000):"full-individual"}[grouping,rows]
            direct=original["comparisons"][original_key]
            require(direct["sample_and_gene_axes_identical"], "Upstream axes differ")
            for field, shape in (("burdens.npy",[rows,269,30]),("mean-burden.npy",[rows,269])):
                r=direct[field]
                require(r["shape"]==shape and r["bitwise_differences"]==r["original_nonfinite"]==r["packaged_nonfinite"]==0,
                        "Packaged original output differs: "+original_key)
    require(original["prepare_only"]["matches_score_export_for_every_byte"] and
            original["grouping_contrast_on_same_1000_samples"]["burdens.npy"]["affected_repeat_indices"]==[1,2] and
            original["grouping_contrast_on_same_1000_samples"]["mean-burden.npy"]["different_values"]==268997,"Grouping evidence differs")
    study, eligibility=load("STUDIES-COMPARISON"),load("STUDIES-ELIGIBILITY")
    require(len(study["P141"]["per_trait_full_sample"])==5 and sum(study["P154"]["release_rows"].values())==3488896 and
            all(v["nominal_p_concordant"]==v["signed_beta_concordant"]==1153 for v in study["P154"]["s9_value_comparison"].values())
            and eligibility["parquet_files_scanned"]==158 and eligibility["complete_model_schema_files"]==["example/annotations.parquet"]
            and eligibility["human_participant_scores_recomputed"] is False,"Study comparison scope changed")

def add_uses(papers,ledger,item,roles):
    tid=item["id"]
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles: continue
        role=roles[pid]
        require(role["review_disposition"]=="direct" and tid not in {u["tool_id"] for u in paper["tools"]},"Duplicate/context-only use")
        paper["tools"].append(dict(tool_id=tid,tool=item["name"],evidence_paragraph_sha256=role["primary"]["paragraph_sha256"]))
    rendered=review_uses(papers,ledger,tid,roles,SOURCE)
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles: continue
        r=roles[pid]
        supplemental="supplement_locator" in r
        locator=r.get("supplement_locator") or (paper["fulltext_url"]+" (article body paragraph "+str(r["primary"]["paragraph_index"])+")")
        use,=[u for u in paper["tools"] if u["tool_id"]==tid]
        reviewed,=[e for e in ledger["reviews"] if e["tool_id"]==tid and e["pmcid"]==paper["pmcid"]]
        for entry in (use,reviewed):
            entry.update(evidence_source_kind="primary-reporting-summary" if supplemental else "primary-jats",evidence_locator=locator,
                usage_context="published-human-genetics-method",version_reported=r["version_reported"],source_role_qualification= dict(
                    record=SOURCE,attribution="supplementary reporting summary" if supplemental else "primary article",disposition="direct"))
            if supplemental:
                entry.update(evidence_selection="verified-reporting-summary-literal",evidence_document_sha256=r["supplement_sha256"],
                             evidence_hash_unit=r["anchor_digest_unit"],related_article_context=r["body_context"])
    return rendered

def review(papers,tools,registry,ledger,cache):
    evidence=sources.census(ROOT,DATA,papers,cache)
    groups=[]
    for tid,records in evidence["roles"].items():
        roles={p:r for p,r in records.items() if r["review_disposition"]=="direct"}
        if tid=="deeprvat":
            item,=[t for t in tools if t["id"]==tid]
            definition,=[d for d in registry if d["id"]==tid]
            require(set(item["papers"])==roles.keys() and item["implementation_status"]=="missing","Prior DeepRVAT differs")
            definition.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=SCOPE)
            item.update(definition,implementation_status=STATUS,implementation_scope=SCOPE,implementation_source=ENTRY,
                        source_role_qualification=SOURCE,source_roles_reviewed=2,current_documentation="docs/"+GUIDE,
                        current_qualification=QUAL,original_component_commands=["deeprvat prepare","deeprvat score"],
                        original_component_qualification=DIR+"SCORE-PACKAGED.json",original_component_family_credit=0,
                        study_qualification=DIR+"STUDIES-COMPARISON.json",public_CLI_available=True,global_CLI_dispatch_available=True,
                        new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0,
                        validation_note="Complete simulated score comparison in both grouping conventions. Study cohort scores require controlled data.")
            rendered={}
            for paper in papers:
                pid=paper["paper_id"]
                if pid not in roles:continue
                r=roles[pid]
                use,=[u for u in paper["tools"] if u["tool_id"]==tid]
                reviewed,=[e for e in ledger["reviews"] if e["pmcid"]==paper["pmcid"] and e["tool_id"]==tid]
                a,=[a for a in r["named_paragraphs"] if a["paragraph_sha256"]==use["evidence_paragraph_sha256"]]
                require(use["use_summary"]==reviewed["use_summary"]==r["use_summary"], "Prior study attribution differs")
                for entry in (use,reviewed):
                    entry.update(current_implementation_qualification=QUAL,current_source_role_qualification=SOURCE)
                    if pid=="P154":
                        entry.update(version_reported="1.0",version_source=DIR+"STUDY-METHODS.json")
                rendered[pid]=dict(r,primary=a)
        else:
            if tid in DEFINITIONS:
                name,pattern,role=DEFINITIONS[tid]
                require(not any(i["id"]==tid or i["name"].casefold()==name.casefold() for i in tools+registry),"Existing provider: "+tid)
                scope=next(iter(roles.values()))["scope"]
                if tid=="deepripe":scope="DeepRiPe binding predictions were used in two papers. Software execution remains pending."
                definition=dict(id=tid,name=name,pattern=pattern,role=role,current_coverage="missing",existing_source=None,coverage_note=scope)
                registry.append(definition)
                item=dict(definition,papers=sorted(roles),paper_count=len(roles),implementation_status="missing",
                          implementation_scope=scope,implementation_source=None,source_role_qualification=SOURCE,
                          source_roles_reviewed=len(roles),validation_note="The paper role is reviewed. The software operation is pending.")
                tools.append(item)
            else:
                item,=[t for t in tools if t["id"]==tid]
                require(tid in {"samtools","loftee"} and item["implementation_status"]=="upstream-adapter-validated" and
                        not set(item["papers"]).intersection(roles),"Existing use or status changed")
                item["papers"]=sorted(set(item["papers"]).union(roles))
                item["paper_count"]=len(item["papers"])
                item["additional_source_role_qualification"]=SOURCE
                if tid=="loftee":
                    item["source_roles_reviewed"]=len(item["papers"])
            rendered=add_uses(papers,ledger,item,roles)
        groups.append((item,rendered))
    return evidence,groups

def handover(raw):
    txt=raw.decode()
    changes=(("**284 tool families**","**285 tool families**"),("61 native Java families","62 native Java families"),
             ("2,871 paper–tool observations, 2,829","2,883 paper–tool observations, 2,841"),
             ("506 named tools, including 201 missing labels","512 named tools, including 206 missing labels"),
             ("[Effective registry](sccoda/REGISTRY.json)","[Effective registry](deeprvat/REGISTRY.json)"))
    for old,new in changes:
        require(txt.count(old)==1,"Handover baseline changed: "+old)
        txt=txt.replace(old,new)
    old,=[p for p in txt.split("\n\n") if p.startswith("The next cross-study GWAS priority is DeepRVAT")]
    new=("DeepRVAT computes gene impairment scores with all 30 pretrained networks. Both native grouping modes were validated on all 1,000 simulated samples and 269 genes. "
         "The published workflow pools eleven models into each of two reported repeat channels. Choose the individual mode for one score per checkpoint. "
         "Human cohort scores require controlled participant data. [Scoring commands](deeprvat/WORKFLOW.md) · [Native comparison](deeprvat/NATIVE.md) · "
         "[Published human results](deeprvat/STUDIES.md) · [Reviewed tools](deeprvat/STUDY-ROLES.md)\n\n"
         "SEAK 0.4.3 is the next GWAS priority. The pinned DeepRVAT runtime includes it. Qualify quantitative, binary and conditional score tests against P154. "
         "SnapATAC2 in P043 and P099 is the next cross-study accessibility target. P192 CELLECT remains the separate cell-type enrichment follow-up.")
    return txt.replace(old,new).encode()

def transition(cache):
    verify_receipts()
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,previous.REGISTRY,HANDOVER]}
    keys=[*META[:3],META[7]]
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*keys,previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Prior scCODA catalog differs")
    evidence,groups=review(papers,tools,registry,ledger,cache)
    expected=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,distinct_named_tools=len(tools),implementation_status_counts=dict(counts),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=expected["pending_uses"],deeprvat_qualification=QUAL,rare_variant_and_associated_tools=SOURCE)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"],native=expected["native"],
                                               including_existing_adapters=expected["scoped_families"]+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==expected,"Updated DeepRVAT catalog totals differ")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,evidence])}
    notice=("DeepRVAT pretrained rare-variant scores",
            f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
            f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
            f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
            SCOPE,"Obtain the licensed model ZIP and supply the original annotation order. Source mode averages extra checkpoints in reported "
            "repeats 1 and 2. Use individual mode for one network per channel. Missing inputs produce a visible skip.",GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    plan=after[META[6]].decode()
    for item,roles in groups:
        if item["id"] in {"samtools","loftee"}:
            prefix=f'| {item["name"]} | {len(roles)} | {item["implementation_status"]} |'
            require(plan.count(prefix)==1,"Existing family plan row differs")
            plan=plan.replace(prefix,f'| {item["name"]} | {item["paper_count"]} | {item["implementation_status"]} |')
    after[META[6]]=plan.encode()
    after[HANDOVER]=handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    old,new=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
