"""Add the source-verified Tracer software and its specifically qualified native operations to the fixed review."""
import argparse
from collections import Counter
import json
from pathlib import Path

import beast2_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from tracer.source_roles import audit

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "2cf34340a9d85db7e28fd46346ea26c23d489527"
SCIENCE = "eebd67680621919ca1e91b7abe9a667bfc05258b"
DIR = "docs/literature/tracer/"
SOURCE, SCOPE, REGISTRY = [DIR + name for name in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
NOTICE, GUIDE = "tracer-notice", "literature/tracer/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/TracerCli.java"
COMMANDS = ["tracer summarize", "tracer plot"]
STATUS = "native-subset-validated"
METHODS = {
    "P002": "The published Methods cite Tracer and list the Tracer 1.7 software article as CR104. This entry records the bibliographic attribution.",
    "P041": "Used Tracer v1.7 to inspect effective sample size (ESS) for model parameters in human mitochondrial analyses and judged mixing adequate when ESS exceeded 200.",
}
NOTES = {
    "P002": "Bibliographic method attribution only. The software citation is CR104.",
    "P041": "Supplementary Note 7 reports Tracer v1.7 and a strict ESS > 200 criterion. The Reporting Summary independently confirms v1.7 on page 2. Neither document identifies the patch release. The historical posterior trace is unavailable for public comparison.",
}
DETAIL = ("Tracer summarizes samples from Bayesian posterior trace logs. The native commands compute posterior statistics, including effective sample size, "
          "and draw trace and marginal-distribution plots. On two public primate runs, 11 of 25 parameters in the shorter run and all 25 in the longer one exceeded ESS 200.")
ACTION = ("Specify burn-in in logged state units. Consider each chain separately when assessing mixing and read the diagnostics for parameters with a constant trace or too few samples. SKIP3 identifies a missing input. FAIL2 identifies an unusable log or incompatible explicit combination.")
PRIORITY = ("**Next source-review opportunity is HaploGrep.** Four human studies explicitly used HaploGrep or HaploGrep2 for mitochondrial lineage assignment. "
            "P041 identifies HaploGrep2 in Supplementary Note 7, P045 identifies Haplogrep in paragraph 34 (CR70), P071 identifies HaploGrep2 in paragraph 21 (CR60), "
            "and P180 identifies HaploGrep2 in paragraph 24 (bib63). Compare the authors’ appropriate classifier release and reference tree against public human controls. "
            "The four locators are preserved for review. Higher-frequency pending tools include MaxQuant (six papers), Guppy (five), DRAGEN (four) and BCL Convert, Harmony imaging and MSFragger (three each). "
            "Their validation still requires matching software, instrument access or original study files. At the previous rate of about 21 families per active day, 221 open labels would take roughly 11 active days if access and complexity stayed comparable. "
            "[P041 Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf#page=25) · "
            "[P045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/) · [P071](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) · "
            "[P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) · [HaploGrep documentation](https://haplogrep.readthedocs.io/en/latest/)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json", "ORIGINAL-COMPARISON.json", "REFERENCES.json", "SOURCE-ROLES.json", "PLOT-COMPARISON.json", "NATIVE-DIAGNOSTICS.json", "NATIVE-REFERENCES.json", "SUPPLEMENT-SCREEN.json"]


def read(filename):
    return json.loads((ROOT / DIR / filename).read_bytes())


def totals():
    old = prior.totals()
    return dict(old, named_labels=old["named_labels"]+1, provider_definitions=old["provider_definitions"]+1,
                observations=old["observations"]+len(METHODS), reviewed_uses=old["reviewed_uses"]+len(METHODS),
                native=old["native"]+1, scoped_families=old["scoped_families"]+1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for fmt, key in [("**{} tool families**", "scoped_families"), ("{} native Java families", "native"),
                     ("{:,} cataloged paper–tool observations", "observations"), ("{} named tools", "named_labels")]:
        previous = fmt.format(prior.totals()[key])
        require(intro.count(previous)==1, "Prior handover count changed")
        intro = intro.replace(previous, fmt.format(totals()[key]))
    old_registry = prior.REGISTRY.removeprefix("docs/literature/")
    require(old_registry in intro and sections.count(prior.PRIORITY)==1, "Previous catalog handover changed")
    intro = intro.replace(old_registry, REGISTRY.removeprefix("docs/literature/"))
    detail = DETAIL + " [Guide and public comparisons](tracer/README.md) · [Paper source audit](tracer/SOURCE-ROLES.json)"
    notes = "\n".join("- **"+pid+"** "+value for pid,value in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s != prior.PRIORITY]]).encode()


def paper_uses(papers, ledger, record):
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in METHODS:
            continue
        src = record["reviewed_roles"][pid]
        require(src["pmcid"] == paper["pmcid"] and src["xml_sha256"] == paper["xml_sha256"], "Paper source identity differs")
        entry = dict(tool_id="tracer", use_summary=METHODS[pid], implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE, role=src["role"]), usage_context="analysis-method-description")
        if src["source_kind"] == "supplementary-pdf":
            pdf = src["evidence_pdf"]
            entry.update(analysis_role="Human mitochondrial posterior mixing diagnostics", evidence_source_kind="supplementary-pdf",
                         evidence_pdf=pdf, evidence_source_url=pdf["source_url"], evidence_locator=pdf["source_url"]+"#page=25",
                         evidence_section=src["section"], evidence_selection="individually-reviewed-supplementary-PDF-page")
            entry["source_role_qualification"]["supporting_locator"] = ("https://pmc-oa-opendata.s3.amazonaws.com/"
                "PMC10733150.1/41586_2023_6831_MOESM2_ESM.pdf#page=2")
            entry["source_role_qualification"]["corroborating_record"] = DIR+"SUPPLEMENT-SCREEN.json"
            version = src["reported_version"]
        else:
            entry.update(analysis_role="Bibliographic method attribution", evidence_section="Methods (bibliographic citation)",
                         evidence_paragraph_index=src["paragraph_index"], evidence_paragraph_sha256=src["paragraph_sha256"],
                         evidence_selection="individually-reviewed-paragraph", matched_text="Tracer",
                         evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+src["pmcid"]+"/#"+src["reference_id"])
            version = None
        paper["tools"].append(dict(entry, tool="Tracer", review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                                   version_reported_near_name=version))
        paper["tools"].sort(key=lambda r: r["tool_id"])
        ledger["reviews"].append(dict(entry, pmcid=paper["pmcid"], doi=paper["doi"], version_reported=version))


def verify_controls():
    build, original = read("BUILD.json"), read("ORIGINAL-COMPARISON.json")
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and set(build["packaged_commands"])=={c.split()[1] for c in COMMANDS},
            "The tested release or public commands differ")
    for name, checksum in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==checksum, "Source differs from the qualified release: "+name)
    require(original["status"]=="PASS" and original["jar_sha256"]==build["jar_sha256"], "Original comparison is incomplete")
    releases = original["releases"]
    require(set(releases)=={"1.7.0","1.7.1","1.7.2"}, "Original release coverage changed")
    for release, results in releases.items():
        cases = results["cases"]
        require(len(cases)==10 and "unequal_steps" in cases, "Scientific controls differ for "+release)
        require(sum(x.get("numeric_values_checked",0) for x in cases.values())==2534 and
                sum(x.get("exact_values",0) for x in cases.values())==2534 and
                all(x.get("maximum_absolute_difference",0)==0 for x in cases.values()), "Original scalar values differ in "+release)
        require(cases["unequal_steps"]["original_rejected"] and cases["unequal_steps"]["native_exit"]==2 and
                cases["strict200"]["chains"]["chain1"]["strict_ess_over_200"]==0, "Sampling steps or strict threshold differ")
        for case, chain, retained, passing in (("short","chain1",4501,11),("long","chain1",9001,25),
                                              ("updated","chain1",4501,10),("combined","combined",9002,6)):
            row = cases[case]["chains"][chain]
            require(row["retained"]==retained and row["strict_ess_over_200"]==passing, "Retention or ESS check differs for "+case)
    refs = read("REFERENCES.json")
    objects = refs["objects"]
    require(refs["status"]=="PASS" and refs["all_full_generations_verified"] and len(objects)==7 and
            sum(r["bytes"] for r in objects)==refs["original_bytes"]==24370263 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in objects),
            "Original release and tutorial files lack complete generation readbacks")
    native_refs = read("NATIVE-REFERENCES.json")
    require(native_refs["status"]=="PASS" and len(native_refs["source_entries"])==13 and len(native_refs["objects"])==1 and
            all(r["full_generation_readback_verified"] and r["generation"] for r in native_refs["objects"]),
            "Numerical source archive lacks complete readback")
    plot = read("PLOT-COMPARISON.json")
    require(plot["status"]=="PASS" and plot["jar_sha256"]==build["jar_sha256"], "Trace plot validation has a different producer")
    expected_parameters = {"TreeHeight", "posterior", "mrcatime(human-chimp)"}
    require(set(plot["cases"])==expected_parameters and
            all(sorted(row["original_state_value_pairs_compared"] for row in chains.values())==[4501,9001]
                for chains in plot["cases"].values()), "Original trace/plot inputs differ")
    for chains in plot["cases"].values():
        for result in chains.values():
            require(result["original_state_value_pairs_compared"]>0 and result["original_density_ordinates_compared"]==512 and
                    result["original_display_interior_points_compared"]>0 and
                    max(result["max_density_error"],result["max_display_interpolation_error"])<=1e-9*max(result["peak_density"],1),
                    "Original trace points or marginal density ordinates differ")
    docs = read("SUPPLEMENT-SCREEN.json")["documents"]
    hits = [(d["paper_id"], x["page"]) for d in docs for x in d["matched_pages"]]
    require(len(docs)==14 and len({d["paper_id"] for d in docs})==6 and sorted(hits)==[("P041",2),("P041",25)],
            "Supplemental source roles differ")
    optical = [page for d in docs for page in d.get("optical_pages", [])]
    require(sum(d["pages"] for d in docs)==444 and sum(d["pages_with_extractable_text"] for d in docs)==420 and
            len(optical)==24 and all(page["matches"]==0 for page in optical) and
            sum(page["ocr_words"] for page in optical)==10212, "Image-only supplementary pages need review")
    diagnostics = read("NATIVE-DIAGNOSTICS.json")
    require(diagnostics["status"]=="PASS" and diagnostics["producer_sha256"]==build["jar_sha256"], "Native diagnostic producer differs")
    expected = {"defaults":0, "explicit-burn":0, "combined":0, "missing":3, "excess-burn":2, "irregular":2,
                "duplicated-chain":2, "preexisting-output":2, "copied-input":0}
    require({r["case"]: r["exit_code"] for r in diagnostics["cases"]}==expected and all(r["passed"] for r in diagnostics["cases"]),
            "Native failure or output protection case differs")
    for field in ("combined_conflicting_category_omitted", "nonfinite_samples_retained_and_flagged",
                  "constant_ess_unavailable", "all_source_hashes_unchanged", "separately_named_identical_chain_warning_verified"):
        require(diagnostics[field], "Native diagnostic differs: "+field)
    return build


def qualify():
    build = verify_controls()
    evidence = {}
    for filename in EVIDENCE:
        published = raw_git(SCIENCE, DIR+filename)
        require(json.loads(published)==read(filename), "Published scientific source differs: "+filename)
        evidence[filename] = sha(published)
    return dict(jar_sha256=build["jar_sha256"], jar_bytes=build["jar_bytes"], source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence, public_commands=COMMANDS, native_commands=COMMANDS, upstream_commands=[])


def transition(cache, supplement):
    before = {p:raw_git(BASE,p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    source = audit(cache, supplement)
    require(source==read("SOURCE-ROLES.json") and set(source["reviewed_roles"])==set(METHODS), "Full paper and supplement audit differs")
    scope = qualify()
    require(all(r["id"]!="tracer" for r in [*inventory,*registry]), "Prior catalog already contains this name")
    paper_uses(papers,ledger,source)
    provider = dict(id="tracer", name="Tracer", pattern=r"(?i:\bTracer\s*\(?v?1\.[0-9]+(?:\.[0-9]+)?\b)", role="Bayesian posterior trace diagnostics",
                    current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    registry.append(provider)
    item = dict(provider, papers=sorted(METHODS), paper_count=len(METHODS), implementation_status=STATUS, implementation_source=ENTRY,
                implementation_scope=DETAIL, validation_note=ACTION, public_commands=COMMANDS, native_commands=COMMANDS, upstream_commands=[],
                public_CLI_available=True, global_CLI_dispatch_available=True, current_qualification=SCOPE, source_role_qualification=SOURCE,
                paper_role_coverage=NOTES, current_documentation="docs/"+GUIDE, new_scoped_integration_credit=1, new_native_family_credit=1,
                new_upstream_family_credit=0)
    inventory.append(item)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    observed = sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY, tracer_scope=SCOPE, implementation_status_counts=dict(statuses),
                   paper_tool_observations=observed, distinct_named_tools=len(inventory), reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=observed-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks = reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,
            "Complete inventory and ledger fail the derived census")
    for current, name, key in [(inventory,META[1],"id"),(registry,prior.REGISTRY,"id"),(ledger["reviews"],META[7],"tool_id")]:
        old = json.loads(before[name])
        if name==META[7]:
            old = old["reviews"]
        require(old==[r for r in current if r[key]!="tracer"], "Unrelated catalog row changed: "+name)
    stripped = [dict(p, tools=[r for r in p["tools"] if r["tool_id"]!="tracer"]) for p in papers]
    require(stripped==json.loads(before[META[0]]), "Unrelated article or tool ordering changed")
    require(sorted(p["paper_id"] for p in papers if any(r["tool_id"]=="tracer" for r in p["tools"]))==item["papers"], "Tracer memberships differ")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="unlisted", reviewed_papers=sorted(METHODS),
                 new_observations=len(METHODS), study_method_only=["P041"], bibliographic_method_attribution_only=["P002"],
                 historical_study_logs_replayed=[], implementation_scope=DETAIL, required_actions=ACTION, paper_notes=NOTES,
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p:encode(obj) for p,obj in zip([*META[:3], META[7], SCOPE, REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    roles_text = "P002 records a bibliographic method attribution in reference CR104. P041 "+NOTES["P041"]
    notice = ("Tracer posterior summaries and trace plots", counts, DETAIL+" "+roles_text, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before, after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--p041-supplement", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    missing = [f for f in EVIDENCE if not (ROOT/DIR/f).is_file()]
    if missing:
        parser.exit(3, "SKIP3. Complete qualification for "+", ".join(missing)+"\n")
    before, after = transition(args.xml_cache, args.p041_supplement)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
