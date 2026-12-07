"""Admit P201's independently qualified SUPPA2 workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from importlib import import_module
audit_roles = import_module("suppa2.study_roles").main
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/caviar/REGISTRY.json"
PREVIOUS_NOTICE = "caviar-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,
                       pending_uses=0,scoped_families=352,native=117,upstream=235,missing_labels=206,whole_goal_complete=False)
BASE = "37ea7201b4efe40264871af9bbf4212c9594a815"
SCIENCE = "39b373b3d5338cb51776a5a4791976cf1cea35b5"
DIR = "docs/literature/suppa2/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/SuppaCli.java"
GUIDE = "literature/suppa2/README.md"
NOTICE = "suppa2-notice"
NATIVE = ["suppa2 generate-events","suppa2 psi","suppa2 isoform-psi","suppa2 salmon-matrix"]
UPSTREAM = ["suppa2 original-events","suppa2 original-psi","suppa2 original-isoform","suppa2 original-diff","suppa2 original-cluster"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P201":"The authors used SUPPA2 2.3 to enumerate annotated splice events from Ensembl GRCh38 release 110. They calculated sample PSI from Salmon 1.9.0 transcript TPMs. Their population contrasts used a separate fractional regression."}
DETAIL = ("SUPPA2 quantifies alternative splicing from transcript annotations and abundances. Java generates strict and variable-boundary event definitions, "
          "creates Salmon expression matrices and estimates event or transcript PSI. The original 2.3 and 2.4 workflows also run differential splicing and event clustering.")
NOTES = {"P201":"The original study script requested strict definitions for seven event classes. The exact Ensembl release yielded 297,986 definitions matching the original, including 123,567 in the five classes used downstream. "
         "An independent human chromosome 19 comparison checked 80,828 event and isoform rows across strict, variable and pooled annotations. "
         "The paper reports 419, 515 and 738 significant event incidences across three population contrasts. The printed and plotted population sharing counts disagree. Original whole-blood TPMs from 115 participants require controlled access. In two independent public libraries, exact GENCODE identifiers yielded no finite PSI values against this Ensembl annotation. Explicit stable-ID matching yielded 104,285 finite and 142,849 missing values."}
ACTION = ("Check the genome assembly, transcript IDs and annotation release. A missing transcript can produce NA in event PSI. A zero denominator yields an undefined ratio. "
          "SKIP3 records a missing input or runtime. FAIL2 records invalid input or an upstream process error, including the original 2.3 classical differential test that failed on the measured tutorial data. Inspect the run warnings, correct the input and use a fresh destination.")
NEXT = ("**Next priority is RareEffect (P141).** The authors archived the exact SAIGE 1.5.2 release and gene-level heritability and variant-level effect estimates from 100 UK Biobank phenotypes. "
        "These support source and summary-level comparisons. Use the authorized Linux host for package fitting on public sample inputs. Individual UK Biobank genotypes and phenotypes require approved access. "
        "[P141](https://doi.org/10.1038/s41588-026-02705-9) · [Publication software](https://zenodo.org/records/20933696) · [Study summary data](https://zenodo.org/records/20935280)")

def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**352 tool families**","**353 tool families**"),("117 native Java","118 native Java"),
                    ("206 missing labels","205 missing labels"),("caviar/REGISTRY.json","suppa2/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is SUPPA2")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 206")]
    eta = ("**Estimated time for the remaining 205 named tools.** Between November 23 and December 7, 130 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 205 in about 3.2 weeks. The two individual weeks resolved 30 and 101 labels, equivalent to 2.0–6.8 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 205, equivalent to 7.7 weeks if the net pace continues. "
           "Of the 205 outstanding labels, 193 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native splice events](suppa2/EVENTS.md) · [Original workflows](suppa2/ORIGINAL.md) · [Study comparisons](suppa2/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P201"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


def qualify():
    names = [
        "BUILD.json","README.md","NATIVE.md","EVENTS.md","ORIGINAL.md","PAPERS.md","SOURCE-ROLES.json",
        "NATIVE-EVENTS.json","ISOFORM-SPLIT.json","EVENTS-DIAGNOSTICS.json","EVENTS-REFERENCE.json","EVENTS-RETENTION.json",
        "NATIVE-COMPARISON.json","NATIVE-REFERENCES.json","NATIVE-RETENTION.json","ORIGINAL-RUNTIME.json","ORIGINAL-DIRECT.json",
        "ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-SCIENCE.json","ORIGINAL-TUTORIAL.json","ORIGINAL-REFERENCES.json","ORIGINAL-MEMBERSHIPS.json",
        "STUDY-PUBLISHED.json","STUDY-MEASURED.json","STUDY-NATIVE.json","STUDY-SOURCE-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
    ]
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE,DIR+name)
        local = (ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from source commit: "+name)
        hashes[name] = sha(raw)
        if name.endswith(".json"):
            data[name] = json.loads(raw)
            if "status" in data[name]: require(data[name]["status"]=="PASS","Unqualified evidence: "+name)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(jar=="9333401f73d9ebcb1b8250813775fc54ee4ff324f59a0a64fd8563c54e667f8e" and
            build["implementation_commit"]=="efca50ebb25d5a95f1e6839868559e071a40b3e1" and build["jar_bytes"]==252648902 and
            build["tests_passed"]==len(build["tests"])==14 and len(build["packaged_entry_sha256"])==24,"Packaged implementation changed")
    for name in ["NATIVE-EVENTS.json","ISOFORM-SPLIT.json","EVENTS-DIAGNOSTICS.json","NATIVE-COMPARISON.json",
                 "NATIVE-RETENTION.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","STUDY-NATIVE.json"]:
        require(data[name]["jar_sha256"]==jar,"The endpoint has a different artifact in "+name)
    paper = data["SOURCE-ROLES.json"]
    require(paper["articles"]==250 and paper["catalog_tool_uses"]==2990 and paper["direct_applications"]==["P201"] and
            list(paper["source_roles"])==["P201"] and paper["source_roles"]["P201"]["references"]==["bib39"],"Paper role census differs")
    events = data["NATIVE-EVENTS.json"]
    require(events["matched_event_or_isoform_rows"]==80828 and events["visualization_exons"]==202751 and
            events["differing_positive_order"]==0 and len(events["comparisons"])==23 and
            all(all(r[k]==0 for k in ("missing","extra","denominator_mismatches","positive_mismatches")) and
                all(r.get("track",{}).get(k,0)==0 for k in ("missing","extra")) for r in events["comparisons"]),"Event comparison differs")
    require(data["EVENTS-REFERENCE.json"]["full_generation_readback"] and data["EVENTS-REFERENCE.json"]["exon_rows"]==85471 and
            data["EVENTS-RETENTION.json"]["complete_member_readback"] and data["EVENTS-RETENTION.json"]["files"]==44 and
            data["ISOFORM-SPLIT.json"]["exact_numeric_values"]==12 and
            Counter(r["exit_code"] for r in data["EVENTS-DIAGNOSTICS.json"]["cases"])=={0:2,2:6,3:1} and
            data["EVENTS-DIAGNOSTICS.json"]["existing_output_unchanged"],"Annotation references, diagnostics or split-locus evidence differ")
    quant = data["NATIVE-COMPARISON.json"]
    require(quant["matrix"]["cells"]==1202406 and quant["matrix"]["max_abs_finite_error"]==0 and quant["original_isoforms"]==12690 and
            len(quant["comparisons"])==5 and all(v["max_abs_finite_error"]==0 for r in quant["comparisons"]
            for k,v in r.items() if k.startswith("original_")) and data["NATIVE-REFERENCES.json"]["full_generation_readback"] and
            data["NATIVE-RETENTION.json"]["members_fully_read_back"]==7,"Native human PSI comparisons or readbacks differ")
    original = data["ORIGINAL-COMPARISON.json"]
    original_ref = data["ORIGINAL-REFERENCES.json"]["objects"]
    require(original["attempts"]==20 and original["reportable"]==19 and original["byte_identical_files"]==82 and
            original["bytes"]==76387130 and set(data["ORIGINAL-RUNTIME.json"]["releases"])=={"2.3","2.4"} and
            len(original_ref)==8 and all(x["full_readback"] for x in original_ref) and all(
                data["ORIGINAL-MEMBERSHIPS.json"][v+"_strict"]["same_key_and_memberships"]==11059 for v in ["2.3","2.4"]) and
            data["ORIGINAL-DIAGNOSTICS.json"]["matched_original_NA"]==data["ORIGINAL-DIAGNOSTICS.json"]["matched_original_nan"]==6,
            "Original software outcomes or reference checks differ")
    tutorial=data["ORIGINAL-TUTORIAL.json"]
    require(tutorial["common_events"]==163473 and tutorial["only_deposited"]==15635 and tutorial["columns"][0]["finite"]==89532 and
            tutorial["columns"][0]["matching_NaN"]==73941 and data["ORIGINAL-SCIENCE.json"]["all_members_reverified"],
            "Released tutorial or private scientific readback differs")
    require_study(data)
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)



def require_study(data):
    source = data["STUDY-PUBLISHED.json"]
    printed = source["original_text"]
    require(printed["event_union"]==40483 and printed["population_totals"]=={"KOR":38611,"MTW":39728,"SMB":39769} and
            sorted(printed["significant_event_incidences"].values())==[419,515,738] and
            "disagree" in source["qualification"] and len(source["ensembl_dnm3"]["denominator"])==4,
            "Study figure, population or DNM3 source evidence differs")
    study = data["STUDY-NATIVE.json"]
    require(study["total_annotation_events"]==297986 and study["five_downstream_classes"]==123567 and study["visualization_exons"]==1258907 and
            len(study["whole_reference"])==7 and all(r["native"]["events"]==r["packaged_original"]["events"] and
            all(r[t]["track"][k]==0 for t in ("native","packaged_original") for k in ("missing","extra"))
            for r in study["whole_reference"]),"Full P201 reference reconstruction differs")
    controls = study["public_measurements"]
    require(set(controls)=={"exact","ensembl-stable"} and controls["exact"]["native"]["psi"]["finite"]==0 and
            controls["ensembl-stable"]["native"]["psi"]["finite"]==104285 and controls["ensembl-stable"]["native"]["psi"]["missing"]==142849 and all(
            r["native"]["psi"]["events"]==r["packaged_original"]["psi"]["events"]==123567 for r in controls.values()) and all(
            r[t][stat]["maximum_scaled_error"]<=1e-12 for r in controls.values()
            for t in ["native","packaged_original"] for stat in ["psi","tpm"]),"Independent measured P201-profile PSI differs")
    require(data["STUDY-SOURCE-REFERENCES.json"]["all_generation_bytes_read_back"] and len(data["STUDY-SOURCE-REFERENCES.json"]["references"])==10 and
            data["STUDY-SOURCE-REFERENCES.json"]["total_bytes"]==261789639,"Study reference restoration differs")
    retained = data["STUDY-PRIVATE-RETENTION.json"]
    require(retained["logical_products"]==17 and retained["unique_archived_objects"]==10 and retained["manifest_readback"] and
            retained["all_products_decompressed_and_sha256_verified"],"Study private checksum recovery differs")


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, PREVIOUS_REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], PREVIOUS_REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == PREVIOUS_TOTALS, "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "suppa2"]
    provider, = [r for r in registry if r["id"] == "suppa2"]
    require(item["papers"] == ["P201"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous SUPPA2 coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P201"]
    src = record["source_roles"]["P201"]
    primary, = [p for p in src["passages"] if p["section"] == "Subjects, material, and methods / Differential alternative splicing analysis" and p["index"]==8]
    matching = [r for r in paper["tools"] if r["tool_id"]=="suppa2"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="suppa2"]
    require(paper["xml_sha256"]==src["source_sha256"] and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed), "P201 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P201"],implementation_scope_note=NOTES["P201"],
                 source_role_qualification=dict(record=SOURCE,role=src["role"],reported_version="2.3",
                        qualified_releases=["2.3","2.4"],methods_paragraphs=[8,9],references=src["references"]))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 193, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, suppa2_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "suppa2"] == [x for x in old if x[key] != "suppa2"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "suppa2"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P201"],
                  new_observations=0, quantitatively_checked_papers=["P201"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("SUPPA2 and P201 human alternative splicing", counts, DETAIL + " P201 " + NOTES["P201"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "suppa2", notice))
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
