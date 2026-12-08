"""Admit P180's independently qualified HapNe-IBD workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
import subprocess
from pathlib import Path

from importlib import import_module
audit = import_module("hapne_ibd.study_roles").audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/rareeffect/REGISTRY.json"
PREVIOUS_NOTICE = "rareeffect-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,pending_uses=0,scoped_families=354,native=119,upstream=235,missing_labels=204,whole_goal_complete=False)
BASE = "52b0c79308edda8bedc888b9cfc0d169e9599ba7"
SCIENCE = "3453e592962754ffb5c0369b91bcfde7f4f08d31"
DIR = "docs/literature/hapne-ibd/"
SOURCE, SCOPE, REGISTRY = [DIR+n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/HapNeCli.java"
GUIDE = "literature/hapne-ibd/README.md"
NOTICE = "hapne-ibd-notice"
NATIVE = ["hapne-ibd "+s for s in ("split-vcf","histogram","predict","fit-constant","fit-history")]
UPSTREAM = ["hapne-ibd original","hapne-ibd original-hist"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P180":"The authors used HapNe-IBD to estimate recent effective population sizes in four modern Armenian groups from within-group hap-IBD segments at least 3 cM long. Figure S15 presents the haploid population histories."}
DETAIL = ("HapNe-IBD estimates recent effective population sizes from shared genomic segment lengths. "
          "Java prepares phased chromosome-arm genotypes and histograms, predicts segment counts and fits constant or fixed-knot demographic histories. "
          "The original Python workflow performs regularized inference, arm resampling and uncertainty estimation.")
NOTES = {"P180":"Four measured Armenian groups were reanalyzed from 36 public genomes. The 39-arm analysis found 33 Central, 10 Eastern, 123 Western and 141 Sasun segments at least 3 cM long before truncation by the histogram length range. "
         "Sasun had the lowest estimate in both analyses for all 100 comparable generations, but none of the 400 new uncertainty intervals overlapped the digitized published bands. The authors did not specify the HapNe release or deposit the exact phased inputs used for Figure S15."}
ACTION = ("Supply the full diploid sample count, including people without a retained segment, the matching genetic map and a histogram for every analyzed chromosome arm. "
          "HapNe-IBD assumes contemporaneous samples. Check region filtering and sparse or near-boundary fits before interpreting the trajectory. "
          "SKIP3 reports an unavailable input or runtime. FAIL2 reports invalid input or a failed analysis. Read WARNINGS.txt and retry with a fresh output directory.")
NEXT = ("**Next priority is IBIS (P078).** The study measured how genotype coverage affects precision and recall of long shared segments in ancient genomes. "
        "It specifies IBIS 1.20.9, publishes benchmarking code and identifies the empirical genomes. IBIS has a GPL-3 release, and existing human genotype panels allow an independent modern control. "
        "[P078](https://doi.org/10.1038/s41588-023-01582-w) · [IBIS](https://github.com/williamslab/ibis) · [Study code](https://github.com/hringbauer/ancIBD)")
REQUIRED_EVIDENCE = {"README.md","BUILD.json","NATIVE.md","MODEL.md","ORIGINAL.md","PAPERS.md","SOURCE-ROLES.json","NATIVE-COMPARISON.json","NATIVE-RETENTION.json","MODEL-COMPARISON.json","MODEL-REFERENCES.json","MODEL-RETENTION.json","MODEL-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json","ORIGINAL-TRUTH.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-REFERENCES.json","ORIGINAL-RUNTIME.json","ORIGINAL-RETENTION.json","STUDY-PACKAGE-PREP.json","STUDY-FIGURES.json","STUDY-COMPARISON.json","STUDY-FIGURE-S15.tsv","STUDY-COMPARISON.tsv","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json"}

def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for old,new in [("**354 tool families**","**355 tool families**"),("119 native Java","120 native Java"),("204 missing labels","203 missing labels"),("rareeffect/REGISTRY.json","hapne-ibd/REGISTRY.json")]:
        require(intro.count(old)==1,"Previous handover changed")
        intro=intro.replace(old,new)
    previous,=[s for s in sections if s.startswith("**Next priority is HapNe-IBD")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 204")]
    eta=old_eta.replace("204","203").replace("131 labels","132 labels").replace("102 labels","103 labels").replace("7.6 weeks","7.4 weeks").replace("192 occur","191 occur")
    other=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [previous,old_eta,*other]]
    links=" [Demographic model](hapne-ibd/MODEL.md) · [Original inference](hapne-ibd/ORIGINAL.md) · [Study comparison](hapne-ibd/PAPERS.md)"
    return "\n\n".join([title,intro,DETAIL+links,NOTES["P180"],ACTION,NEXT,*other,eta,*history]).encode()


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
                expected = "PASS_WITH_DIFFERENCES_FROM_PUBLISHED_CURVES" if name=="STUDY-COMPARISON.json" else "PASS"
                require(data[name]["status"]==expected,"Unqualified evidence: "+name)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["tests_passed"]==len(build["tests"]) and len(build["packaged_entry_sha256"])>=25,"Missing packaged classes or tests")
    require(all(rc.get("jar_sha256",jar)==jar for rc in data.values()),"Artifact hashes differ")
    model=data["MODEL-COMPARISON.json"]["totals"]
    require((model["cases"],model["independent_fits"],model["region_bins"],model["numeric_forward_values"])==(26,11,15776,47328),"Model comparison differs")
    require(data["MODEL-REFERENCES.json"]["generations"]==8 and data["MODEL-RETENTION.json"]["full_member_readback"] and len(data["MODEL-DIAGNOSTICS.json"]["cases"])==9,"Model retention or diagnostic scope differs")
    require(data["SOURCE-ROLES.json"]["direct_applications"]==["P180"] and len(data["NATIVE-COMPARISON.json"]["panels"])==2,"Study attribution or independent genotype preparation differs")
    require(len(data["ORIGINAL-COMPARISON.json"]["source_tests"])==8 and len(data["ORIGINAL-DIAGNOSTICS.json"]["checks"])==8 and data["ORIGINAL-TRUTH.json"]["published_true_segments"]==2019990,"Original inference results differ")
    prep=data["STUDY-PACKAGE-PREP.json"]
    require((prep["partitions"],prep["bin_records"],prep["phased_genotype_cells"])==(156,6240,27322819),"Study cohort partition checks differ")
    study=data["STUDY-COMPARISON.json"]
    groups=study["groups"]
    require(study["samples"]==36 and study["genotype_calls_verified"]=={"sites":838427,"genotype_calls":30183372}
            and {g:v["at_least_3"] for g,v in groups.items()}=={"Central":33,"Eastern":10,"Western":123,"Sasun":141},
            "Measured P180 subjects, genotypes or segment counts differ")
    profiles=[p for g in groups.values() for p in g["profiles"].values()]
    require(len(profiles)==8 and all(p["source_and_package_csv_and_bootstraps_byte_identical"] for p in profiles)
            and sum(p["compared_bootstrap_values"] for p in profiles)==89200 and sum(p["curve_quantile_values"] for p in profiles)==3500
            and sum(g["profiles"]["125"]["source_and_published_shaded_bands_overlap"] for g in groups.values())==0,
            "P180 original fits or intervals differ")
    require(data["STUDY-PRIVATE-RETENTION.json"]["full_private_readback"] and data["STUDY-PRIVATE-RETENTION.json"]["scientific_path_count"]==1650 and len(data["STUDY-REFERENCES.json"]["new_public_references"])==20, "Study inputs or outputs missing from verified storage")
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
    item, = [r for r in tools if r["id"] == "hapne-ibd"]
    provider, = [r for r in registry if r["id"] == "hapne-ibd"]
    require(item["papers"] == ["P180"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous HapNe-IBD coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P180"]
    src = record["source_roles"]["P180"]
    primary, = [p for p in src["passages"] if p["section"] == "Material and methods / Population genomic analyses" and p["index"]==22]
    matching = [r for r in paper["tools"] if r["tool_id"]=="hapne-ibd"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="hapne-ibd"]
    require(paper["xml_sha256"]==src["source_sha256"] and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed), "P180 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P180"],implementation_scope_note=NOTES["P180"],
                 source_role_qualification=dict(record=SOURCE,role=src["role"],reported_version="not specified",
                        qualified_releases=["1.20240807"],methods_paragraphs=[22],references=src["references"]))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 191, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, hapne_ibd_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "hapne-ibd"] == [x for x in old if x[key] != "hapne-ibd"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "hapne-ibd"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P180"],
                  new_observations=0, quantitatively_checked_papers=["P180"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("HapNe-IBD demographic history from shared genomic segments", counts, DETAIL + " P180 " + NOTES["P180"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "hapne-ibd", notice))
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
