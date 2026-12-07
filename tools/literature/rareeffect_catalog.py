"""Admit P141's independently qualified RareEffect workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
import subprocess
from pathlib import Path

from importlib import import_module
audit = import_module("rareeffect.study_roles").audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/suppa2/REGISTRY.json"
PREVIOUS_NOTICE = "suppa2-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,
                       pending_uses=0,scoped_families=353,native=118,upstream=235,missing_labels=205,whole_goal_complete=False)
BASE = "0d78808ba7003c03ace2c2f3c12435a1a7f67d4e"
SCIENCE = "21c0dcab0d39db8fb96f8f7329b6c3b49dd006b7"
DIR = "docs/literature/rareeffect/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/RareEffectCli.java"
GUIDE = "literature/rareeffect/README.md"
NOTICE = "rareeffect-notice"
NATIVE = ["rareeffect prepare","rareeffect fit","rareeffect score","rareeffect summary"]
UPSTREAM = ["rareeffect original","rareeffect original-score"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P141":"The authors used RareEffect to estimate gene-level heritability and variant effects by empirical Bayes shrinkage. They assessed signed estimates in UK Biobank exomes and used the estimated effects in rare-variant risk scores."}
DETAIL = ("RareEffect estimates gene heritability and variant effects using loss-of-function, missense and synonymous variants. "
          "Java prepares allele dosages, fits quantitative or binary traits, scores participants and summarizes the released estimates. "
          "The original SAIGE v1.5.2 workflows fit genes and calculate risk scores from PLINK genotypes.")
NOTES = {"P141":"The authors released 3,034 gene–trait estimates and 407,378 effect rows across 100 UK Biobank phenotypes. "
         "Measured public validation used LDLR gene expression in 445 GEUVADIS participants and recorded sex as a negative control in 2,504 participants. "
         "In an independent 3,202-sample APOC3 panel, 50 participants had nonzero scores from verified allele dosages. The archived reader changed five scores when a group revisited the first BIM marker. Serum triglycerides were unavailable. Re-estimating the UK Biobank models and evaluating individual prediction requires authorized participant data."}
ACTION = ("Check the PLINK ALT and REF convention, retained annotation groups and sample identifiers. The archived PLINK reader can misread the first BIM marker when a group revisits it after another marker. Check marker order and compare the scored genotypes. Fit one gene at a time. "
          "A large dense Java model can exceed its memory allowance. Use the original sparse R workflow if needed. "
          "SKIP3 identifies unavailable inputs or runtimes. FAIL2 identifies invalid data or failed execution. Read the warnings and retry in a fresh output directory.")
NEXT = ("**Next priority is HapNe-IBD (P180).** The authors inferred Armenian effective population size from retained identity-by-descent segments at least 3 cM long. "
        "Their genotype data and the HapNe implementation are public. Verify the selected sample groups, genetic map and segment filters before comparing demographic trajectories. "
        "[P180](https://doi.org/10.1016/j.ajhg.2024.10.022) · [Study genotypes](https://doi.org/10.6084/m9.figshare.27277578) · [HapNe](https://github.com/PalamaraLab/HapNe)")
REQUIRED_EVIDENCE = {
    "BUILD.json","README.md","FIT.md","NATIVE.md","ORIGINAL.md","PAPERS.md","SOURCE-ROLES.json",
    "FIT-COMPARISON.json","FIT-DIAGNOSTICS.json","FIT-REFERENCES.json","FIT-RETENTION.json","NATIVE-COMPARISON.json",
    "ORIGINAL-REFERENCES.json","ORIGINAL-SOURCE.json","ORIGINAL-RUNTIME.json","ORIGINAL-COMPARISON.json",
    "ORIGINAL-CURSOR.json","ORIGINAL-UNCERTAINTY.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RETENTION.json","NATIVE-RETENTION.json",
    "STUDY-REFERENCES.json","STUDY-SUMMARIES.json","STUDY-PREDICTION.json","STUDY-FIGURES.json",
    "STUDY-APOC3-REFERENCES.json","STUDY-APOC3.json","STUDY-ORDER-CONTROL.json","STUDY-NATIVE.json","STUDY-PRIVATE-RETENTION.json",
}


def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**353 tool families**","**354 tool families**"),("118 native Java","119 native Java"),
                    ("205 missing labels","204 missing labels"),("suppa2/REGISTRY.json","rareeffect/REGISTRY.json")]:
        require(intro.count(old)==1,"Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [line for line in sections if line.startswith("**Next priority is RareEffect")]
    old_eta, = [line for line in sections if line.startswith("**Estimated time for the remaining 205")]
    eta = old_eta.replace("205","204").replace("130 labels","131 labels").replace("101 labels","102 labels")
    eta = eta.replace("3.2 weeks","3.1 weeks").replace("7.7 weeks","7.6 weeks").replace("193 occur","192 occur")
    other = [line for line in sections if line.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [line for line in sections if line not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native fit](rareeffect/FIT.md) · [Original workflows](rareeffect/ORIGINAL.md) · [Study comparisons](rareeffect/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P141"],ACTION,NEXT,*other,eta,*history]).encode()


def qualify():
    paths = subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names = sorted(path[len(DIR):] for path in paths if path.endswith((".json",".md",".tsv")) and "CLEANUP" not in path)
    require(REQUIRED_EVIDENCE.issubset(names),"Missing science evidence: "+str(REQUIRED_EVIDENCE.difference(names)))
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE, DIR+name)
        local = (ROOT/DIR/name).read_bytes()
        require(raw == local or raw == local.replace(b"\r\n",b"\n"), "Evidence differs from frozen commit: "+name)
        hashes[name] = sha(raw)
        if name.endswith(".json"):
            data[name] = json.loads(raw)
            if "status" in data[name]:
                expected = "PASS_WITH_REPRODUCED_ORIGINAL_READER_DISCREPANCY" if name=="STUDY-NATIVE.json" else "PASS"
                require(data[name]["status"]==expected,"Unqualified evidence: "+name)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["tests_passed"]==len(build["tests"]) and len(build["packaged_entry_sha256"])>=34,
            "Targeted tests or class/resource receipt missing")
    require(all(receipt.get("jar_sha256",jar)==jar for receipt in data.values()),"Artifact hashes differ")
    require(len(data["ORIGINAL-COMPARISON.json"]["cases"])==11 and len(data["ORIGINAL-DIAGNOSTICS.json"]["cases"])==6,
            "Upstream workflow or diagnostic cases differ")
    order=data["STUDY-ORDER-CONTROL.json"]
    require(order["samples"]==3202 and order["unmodified_R_vs_vcf"]["PRS"]["affected"]==5
            and order["padded_unmodified_R_vs_vcf"]["PRS"]["affected"]==0 and order["original_nonzero_totals"]==48
            and order["expected_nonzero_totals"]==50,"Original PLINK cursor controls differ")
    fit = data["FIT-COMPARISON.json"]
    require(fit["jar_sha256"]==jar and len(fit["cases"])==16 and all(not r["out_of_tolerance"] for r in fit["cases"]),
            "Native fit comparisons incomplete")
    require(data["SOURCE-ROLES.json"]["direct_applications"]==["P141"] and data["ORIGINAL-SOURCE.json"]["identical_git_blobs"]==481,
            "Source application or archive differs")
    require(data["FIT-REFERENCES.json"]["complete_generation_readbacks"]==4 and data["FIT-RETENTION.json"]["all_members_read_back"]
            and len(data["FIT-DIAGNOSTICS.json"]["cases"])==7,"Native fit retention or failures differ")
    require({r["trait"] for r in fit["cases"]}=={"quantitative","binary"} and sum(r["flipped"] for r in fit["cases"])>=2
            and sum(r["checks"]["numeric"] for r in fit["cases"])==990 and sum(r["annotations"]==3 for r in fit["cases"])>=4 and any(r["firth_replacements"] for r in fit["cases"]),
            "Native model branch coverage differs")
    study=data["STUDY-SUMMARIES.json"]
    require((study["traits"],study["trait_gene_rows"],study["total_effects"])==(100,3034,407378)
            and data["STUDY-PREDICTION.json"]["phenotypes_joined"]==100 and data["STUDY-APOC3.json"]["samples"]==3202,
            "Study summaries or independent measured APOC3 panel differ")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, PREVIOUS_REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], PREVIOUS_REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == PREVIOUS_TOTALS, "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "rareeffect"]
    provider, = [r for r in registry if r["id"] == "rareeffect"]
    require(item["papers"] == ["P141"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous RareEffect coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P141"]
    src = record["source_roles"]["P141"]
    primary, = [p for p in src["passages"] if p["section"] == "Results / UKB WES data analysis" and p["index"]==10]
    matching = [r for r in paper["tools"] if r["tool_id"]=="rareeffect"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="rareeffect"]
    require(paper["xml_sha256"]==src["source_sha256"] and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed), "P141 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P141"],implementation_scope_note=NOTES["P141"],
                 source_role_qualification=dict(record=SOURCE,role=src["role"],reported_version="SAIGE v1.5.2",
                        qualified_releases=["v1.5.2"],methods_paragraphs=[10],references=src["references"]))
    status = "native-subset-validated"
    stale = item["implementation_scope"]
    if stale not in item.get("superseded_coverage_notes", []):
        item.setdefault("superseded_coverage_notes", []).append(stale)
    if stale not in provider.setdefault("superseded_coverage_notes", []):
        provider["superseded_coverage_notes"].append(stale)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True,
                project_adapter_available=True, canonical_adapter_available=True, global_CLI_dispatch_available=True, current_qualification=SCOPE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 192, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, rareeffect_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "rareeffect"] == [x for x in old if x[key] != "rareeffect"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "rareeffect"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P141"],
                  new_observations=0, quantitatively_checked_papers=["P141"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("RareEffect gene heritability and rare-variant effects", counts, DETAIL + " P141 " + NOTES["P141"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "rareeffect", notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
