"""Integrate three source-reviewed Intervene uses and, separately, qualify the native genomic operations."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import nfcore_epigenomics121_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d61341dfebfd4a6d0753564d20cc59a60aa08126"
DIR = "docs/literature/intervene/"
SOURCE, REGISTRY, CAPTION = DIR + "SOURCE-ROLES.json", DIR + "REGISTRY.json", DIR + "P169-CAPTION.json"
QUEUE = "docs/literature/supplementary-tool-roles/QUEUE.json"
ENTRY = "src/main/java/org/jlinalg/cli/InterveneCli.java"
KERNEL = "src/main/java/org/jlinalg/genetics/InterveneIntersections.java"
NOTICE = "intervene-region-sets-notice"
GUIDE = "literature/intervene/WORKFLOW.md"
PATTERN = r"\bIntervene(?=\b|\d)"
TARGETS = {
    "P013": (99, "2e099048c5d3551cc12655b2f279d9fa08759b7227bf4b7b037dc1094f6b48aa",
             "Intervene venn function with the flag --save-overlaps"),
    "P046": (38, "d7ae37bfb415eec12ee0fd39e3bff3e397fedb3a240251df93917b0ec80f9a9b",
             "generate an upset of cCREs and other upset plots"),
}
P046_SCRIPT = "https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig1/Intervene.Both.sh"
P046_USE = ("The paper credits Intervene for UpSet plots of candidate cis-regulatory elements and additional UpSet plots. "
            "The Figure 1 script runs both upset and venn with --save-overlaps on four peak sets in vRG, oRG, OPC and MG order.")
P046_LIMIT = ("The article identifies the published UpSet use. Its Figure 1 script also defines a Venn analysis. "
              "The script alone cannot establish that a Venn graphic was published.")
ROLE = "Intersection and visualization of genomic region sets"
SOURCE_ONLY = "Three source-reviewed uses of genomic interval Venn and UpSet operations. Implementation qualification is pending."
QUALIFIED = "Native Java Venn and UpSet operations compare genomic BED sets and export intersection counts and corresponding interval rows."
ACTION = ("Use compatible genome assemblies and retain the author input order. The studies omit their Intervene releases. "
          "P169's original genome-wide BEDs require approved EGA access and a verified sample/mark mapping.")
REVIEWED = "usage-summary-reviewed; paper-wide-completeness-review-open"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(path):
    return json.loads((ROOT / path).read_bytes())


def totals(qualified=True):
    old = prior.totals()
    return dict(old, named_labels=old["named_labels"] + 1, provider_definitions=old["provider_definitions"] + 1,
                observations=old["observations"] + 3, reviewed_uses=old["reviewed_uses"] + 3,
                native=old["native"] + int(qualified), scoped_families=old["scoped_families"] + int(qualified),
                missing_labels=old["missing_labels"] + int(not qualified))


def audit(papers, cache, supplement_pdf=None):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    queue = json.loads(baseline(QUEUE))
    item, = queue["tools"]
    observations = {r["paper_id"]: r for r in item["uses"]}
    require(item["id"] == "intervene" and set(observations) == {"P013", "P046", "P169"}, "Unexpected queued use")
    census, roles = {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(digest(raw) == paper["xml_sha256"], "Changed frozen primary source: " + pid)
        matches = [r for r in paragraphs(ET.fromstring(raw)) if re.search(PATTERN, r["match_text"], re.I)]
        if matches:
            census[pid] = [r["paragraph_index"] for r in matches]
        if pid not in observations:
            continue
        row = observations[pid]
        require(paper["doi"] == row["doi"] and row["version_reported"] is None, "Study identity/version changed")
        role = {"pmcid": paper["pmcid"], "doi": row["doi"], "xml_sha256": paper["xml_sha256"],
                "operation": row["operation"], "version_reported": None, "use_summary": row["use"],
                "attribution_limit": row["attribution_limit"]}
        if pid in TARGETS:
            expected_index, expected_hash, excerpt = TARGETS[pid]
            matched, = matches
            require(matched["paragraph_index"] == expected_index and digest(matched["text"].encode()) == expected_hash
                    and excerpt in matched["match_text"], "Primary text attribution changed for " + pid)
            role["primary"] = dict(source_kind="primary-jats", section=matched["section"], paragraph_index=expected_index,
                                   paragraph_sha256=expected_hash, source_url=paper["fulltext_url"], excerpt=excerpt)
        else:
            loc = read(CAPTION)
            archived = read("docs/literature/nfcore-p169/PUBLIC-REFERENCE-GCS.json")["files"]["41588_2024_1900_MOESM1_ESM.pdf"]
            require(digest((ROOT / CAPTION).read_bytes()) == "4c2bf5c422d45f9df453ae5b501050cfb6d3d31a131bd85d7dececc7e966ed0c"
                    and loc["source_identity"] == {"bytes": archived["bytes"], "sha256": archived["sha256"]}
                    and loc["source_url"] == archived["source_url"] and archived["full_generation_readback_verified"]
                    and loc["page_number"] == 17 and loc["page_count"] == 19 and loc["named_tool"] == "intervene",
                    "Supplementary caption locator or generation changed")
            if supplement_pdf:
                from supplementary_pdf_evidence import describe
                require(describe(supplement_pdf, loc["source_url"], 1, 17, "intervene") == loc,
                        "Restored P169 page differs from the retained original caption evidence")
            role["primary"] = dict(source_kind="supplementary-pdf", section="Supplementary Figure 9, physical PDF page 17",
                                   evidence_pdf=loc, excerpt="Plots generated using intervene", citation_page=19,
                                   figure_pages=[14, 15, 16, 17])
        roles[pid] = role
    require(census == {k: [v[0]] for k, v in TARGETS.items()}, "Recheck full-text occurrences of Intervene")
    roles["P046"].update(use_summary=P046_USE, attribution_limit=P046_LIMIT, author_script={
        "url": P046_SCRIPT, "bytes": 663, "git_blob": "ddb2360c815de603bfde78c225c2f3d23cfe68d1",
        "sha256": "0371300707d2cabe73936788e489581379189755efac8f02c176e53880a87fa0",
        "operations": ["upset", "venn"], "save_overlaps": True, "input_order": ["vRG", "oRG", "OPC", "MG"]})
    return queue, roles, census


def add_observations(papers, ledger, roles):
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        a = role["primary"]
        common = dict(tool_id="intervene", evidence_source_kind=a["source_kind"], analysis_role=ROLE,
                      use_summary=role["use_summary"], implementation_scope_note=role["attribution_limit"],
                      version_reported_near_name=None, evidence_section=a["section"],
                      source_role_qualification=dict(record=SOURCE, paper_id=pid, operation=role["operation"],
                                                     reported_edition=None), usage_context="analysis-method-description")
        if a["source_kind"] == "supplementary-pdf":
            loc = a["evidence_pdf"]
            common.update(evidence_pdf=loc, evidence_source_url=loc["source_url"],
                          evidence_locator=loc["source_url"] + "#page=17",
                          evidence_selection="individually-reviewed-supplementary-PDF-page")
        else:
            common.update(evidence_paragraph_index=a["paragraph_index"], evidence_paragraph_sha256=a["paragraph_sha256"],
                          evidence_locator=a["source_url"] + " (section: " + a["section"] + ")",
                          matched_text="Intervene", evidence_selection="individually-reviewed-paragraph")
        require(not any(o["tool_id"] == "intervene" for o in paper["tools"]), "Existing Intervene observation")
        paper["tools"].append(dict(common, tool="Intervene", review_status=REVIEWED))
        ledger["reviews"].append(dict(common, pmcid=paper["pmcid"], doi=paper["doi"], version_reported=None))


def frozen_record(before):
    files = {}
    for p in (META[0], META[1], META[2], META[7], prior.REGISTRY):
        files[p] = {"bytes": len(before[p]), "sha256": digest(before[p])}
    return {"commit": BASE, "papers": 250, "named_tools": 571, "observations": 2964,
            "restore": "git cat-file blob COMMIT:PATH", "files": files}


def handover(raw, c, qualified):
    heading, synopsis, rest = raw.decode().split("\n\n", 2)
    for old, new in (("**301 tool families**", f"**{c['scoped_families']} tool families**"),
                     ("71 native Java", f"{c['native']} native Java"), ("2,964 cataloged", "2,967 cataloged"),
                     ("571 named tools", "572 named tools"), ("249 missing labels", f"{c['missing_labels']} missing labels"),
                     (prior.REGISTRY.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))):
        require(synopsis.count(old) == 1, "Missing predecessor handover text: " + old)
        synopsis = synopsis.replace(old, new)
    blocks = rest.split("\n\n")
    old = "The supplementary software queue adds Intervene for follow-up."
    require(sum(p.startswith(old) for p in blocks) == 1, "Preceding supplementary queue summary changed")
    detail = ("Intervene now has three reviewed study uses. P013 saved shared peak intervals, P046 compared "
              "candidate regulatory elements, and P169 plotted seven cell-line peak intersections. " +
              (QUALIFIED + " [Commands and limitations](intervene/WORKFLOW.md)" if qualified else
               "The native genomic operations await upstream comparison.") +
              " [Study sources and frozen catalog checkpoint](intervene/SOURCE-ROLES.json)")
    return "\n\n".join([heading, synopsis, detail, *(p for p in blocks if not p.startswith(old))]).encode()


def transition(cache, qualified=False, supplement_pdf=None):
    before = {p: baseline(p) for p in [*META, SUMS, HANDOVER, QUEUE, prior.REGISTRY]}
    fields = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*fields, prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Preceding 250-paper catalog differs")
    queue, roles, census = audit(papers, cache, supplement_pdf)
    source = {"frozen_predecessor": frozen_record(before), "verified_primary_xmls": len(papers),
              "primary_body_paragraph_matches": census, "roles": {"intervene": roles},
              "upstream": queue["tools"][0]["upstream"], "fully_screened_other_paper_supplements": False,
              "qualified_native_family_credit": int(qualified)}
    if qualified:
        source.update(qualify())
    add_observations(papers, ledger, roles)
    prior_papers = [dict(p, tools=[t for t in p["tools"] if t["tool_id"] != "intervene"]) for p in papers]
    prior_ledger = dict(ledger, reviews=[t for t in ledger["reviews"] if t["tool_id"] != "intervene"])
    require(encode(prior_papers) == before[META[0]] and encode(prior_ledger) == before[META[7]],
            "Original paper and review bytes cannot be reconstructed exactly")
    status, detail = ("native-subset-validated", QUALIFIED) if qualified else ("missing", SOURCE_ONLY)
    qualified_entry = ENTRY if qualified else None
    definition = dict(id="intervene", name="Intervene", pattern=PATTERN, role=ROLE,
                      current_coverage=status, existing_source=qualified_entry, coverage_note=detail)
    item = dict(definition, papers=sorted(roles), paper_count=len(roles), implementation_status=status,
                implementation_source=qualified_entry, implementation_scope=detail, validation_note=ACTION,
                source_role_qualification=SOURCE, new_scoped_integration_credit=int(qualified),
                new_native_family_credit=int(qualified), new_upstream_family_credit=0)
    if qualified:
        item.update(public_CLI_available=True, global_CLI_dispatch_available=True, public_commands=["intervene venn", "intervene upset"],
                    native_source=KERNEL, current_documentation="docs/" + GUIDE, current_qualification=DIR + "ORIGINAL-COMPARISON.json")
    require("intervene" not in {t["id"] for t in [*tools, *registry]}, "Intervene already exists in predecessor")
    tools.append(item)
    registry.append(definition)
    c = totals(qualified)
    statuses = Counter(r["implementation_status"] for r in tools)
    summary.update(distinct_named_tools=len(tools), current_effective_registry=REGISTRY, intervene_study_roles=SOURCE,
                   paper_tool_observations=c["observations"], reviewed_tool_uses=c["reviewed_uses"],
                   pending_tool_use_reviews=c["pending_uses"], implementation_status_counts=dict(statuses),
                   supplementary_pdf_observations=sum(t.get("evidence_source_kind") == "supplementary-pdf"
                       for p in papers for t in p["tools"]))
    summary["integration_family_counts"].update(scoped=c["scoped_families"], native=c["native"],
                including_existing_adapters=c["scoped_families"] + statuses["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == c and summary["supplementary_pdf_observations"] == 5,
            "Effective catalog totals differ")
    corrections = reconcile_named_coverage(tools, registry)
    require(not any(corrections["provider_fields_corrected"].values()), "Unexpected unrelated provider change")
    source["current_counts"] = c
    index = queue["tools"][0]
    index.update(current_catalog_status="three-reviewed-uses-integrated", effective_source_roles=SOURCE,
                 implementation_status=status, queue="Scoped native implementation validated" if qualified else
                 "Three uses are integrated. Validate native Venn and UpSet operations against the original software.")
    p046, = [r for r in index["uses"] if r["paper_id"] == "P046"]
    p046.update(use=P046_USE, attribution_limit=P046_LIMIT, author_script=P046_SCRIPT)
    queue["scope"] = "Software discovered through supplements, with related primary study uses and effective catalog status"
    after = {p: encode(v) for p, v in zip([*fields, REGISTRY], [papers, tools, summary, ledger, registry])}
    after.update({SOURCE: encode(source), QUEUE: encode(queue), HANDOVER: handover(before[HANDOVER], c, qualified)})
    metrics = (f"250 papers · 572 named tools · {c['scoped_families']} validated families "
               f"({c['native']} native, {c['upstream']} upstream) · 2,967 of 2,967 uses reviewed · {c['missing_labels']} missing labels")
    guide = GUIDE if qualified else "literature/intervene/SOURCE-ROLES.json"
    notice = ("Intervene genomic interval intersections", metrics, detail, ACTION, guide, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, roles)], None, notice,
                                      guide_label="Commands and study uses" if qualified else "Study source evidence"))
    # Several historical programs have a reviewed analysis_role but no secondary provider metadata.
    # Their paper cards must still render when another tool on the same paper matches the search.
    page = after[META[8]].decode()
    for old, new in (("esc(t.source_role_qualification.operation)",
                      "esc(t.source_role_qualification?.operation??t.analysis_role)"),
                     ("esc(t.source_role_qualification.reported_edition??'unreported')",
                      "esc(t.source_role_qualification?.reported_edition??t.version_reported_near_name??'unreported')")):
        require(page.count(old) == 1, "Previous browser operation/version expression differs")
        page = page.replace(old, new)
    after[META[8]] = page.encode()
    update_checksums(before, after)
    return before, after


def qualify():
    raise ValueError("Complete native-versus-upstream Intervene output comparisons are required for implementation credit")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--supplement-pdf", type=Path, help="Check the P169 locator from its restored original PDF with the recorded pypdf release")
    parser.add_argument("--stage", choices=("roles", "qualified"), required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    final = args.stage == "qualified"
    if final and not (ROOT / DIR / "ORIGINAL-COMPARISON.json").exists():
        parser.exit(3, "SKIPPED: Complete upstream-versus-native output comparisons are pending. Retain the source-reviewed stage.\n")
    previous, current = transition(args.xml_cache, final, args.supplement_pdf)
    if final:
        _, preliminary = transition(args.xml_cache)
        for path, value in preliminary.items():
            if (ROOT / path).exists() and (ROOT / path).read_bytes() == value:
                previous[path] = value
    update_outputs(ROOT, DATA, SUMS, previous, current, args.apply)
    print(json.dumps(totals(final), sort_keys=True))
