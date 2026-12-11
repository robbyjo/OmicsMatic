"""Apply the P011 DeStruct qualification to the immutable, source-reviewed catalog."""
import argparse
from collections import Counter
import json
import hashlib

import bionano_optical_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "cc61124ca9b6d15c440321a518586db486f6a38f"
DIR = "docs/literature/destruct/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
ROLE_RECORD = "docs/literature/bwa-pairing/SOURCE-ROLES.json"
ENTRY = "src/main/java/org/jlinalg/cli/DestructCli.java"
GUIDE = "literature/destruct/README.md"
NOTICE = "destruct-notice"
TOOL = "destruct"
COMPANION = DIR + "COMPANION-TOOLS.json"
CODE_NOTE = ("The 602 named article-text tools and five additional release-only names give 607 distinct tools. "
             "The 3,078 reviewed article-text uses plus six linked P011 released-code observations give 3,084 documented observations.")
STATUS = "upstream-adapter-validated"
UPSTREAM = ["destruct call"]
NATIVE = ["destruct review", "destruct region-summary"]
HEADLINE = ("250 papers · 602 named article-text tools plus five release-only names · 607 distinct tools · "
            "437 validated families (184 native, 253 upstream) · 3,078 reviewed article-text uses plus six linked P011 "
            "released-code observations · 3,084 documented observations · 0 pending article-text uses · 142 missing article-text labels")
ACTION = ("The original four-BAM P011 joint call was skipped. Its four public BAMs total 331,802,212,414 bytes. "
          "For a study rerun, obtain the BAMs, compatible reference and joint caller configuration. "
          "The Figure 5 caption specifies one-sided tests. Its released code runs two-sided tests. "
          "For SKIP3 restore the named input, runtime or reference. For FAIL2 inspect WARNINGS.md, correct the input or settings "
          "and use a fresh output directory.")


def totals():
    counts = previous.totals()
    return dict(counts, scoped_families=counts["scoped_families"] + 1,
                upstream=counts["upstream"] + 1, missing_labels=counts["missing_labels"] - 1)


def handover(original, description):
    blocks = original.decode().split("\n\n")
    for old, current in [("**436 tool families**", "**437 tool families**"),
                         ("252 upstream integrations", "253 upstream integrations"),
                         ("143 missing labels", "142 missing labels"),
                         ("bionano-optical-mapping/REGISTRY.json", "destruct/REGISTRY.json")]:
        require(blocks[1].count(old) == 1, "Unexpected handover census: " + old)
        blocks[1] = blocks[1].replace(old, current)
    prior = (" DeStruct is an open human cancer structural-variant caller used in P011. "
             "Check the four populations, joint calls and paper-specific read support before implementing it.")
    require(sum(block.count(prior) for block in blocks) == 1, "Previous DeStruct priority changed")
    blocks = [block.replace(prior, "") for block in blocks]
    index, = (i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.**"))
    blocks[index] = (
        "**Remaining software priorities.** imcRtools and cytomapper each appear in P040. The deposited human melanoma "
        "spatial cell object, masks and images permit independent checks of cell neighborhoods and marker gating. "
        "MendelVar (P120) can use published hypothyroidism loci and the public GWAS release excluding 23andMe to review "
        "disease-gene intersections. Check the applicable terms for each annotation database. NS-Forest (P096) has "
        "deposited adult and pediatric marker tables with F-beta values. pycisTarget (P008) has public human scATAC-seq "
        "and atlas code for motif enrichment. Mondrian (P011) has a public two-BAM breakpoint fixture. Each family covers "
        "one paper and has identifiable inputs and a study measurement or upstream control. "
        "[P040 imaging objects](https://doi.org/10.5281/zenodo.20038486) · "
        "[P120 GWAS and supplements](https://doi.org/10.1038/s41588-025-02410-z) · "
        "[P096 marker sheets](https://doi.org/10.1038/s41588-024-01990-6) · "
        "[P008 atlas](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas) · "
        "[P011 caller control](destruct/ORIGINAL.md)"
    )
    blocks.insert(index + 1,
        "**Runtime-dependent priorities.** MaxQuant leads with six papers, followed by Guppy (five) and MSFragger (three). "
        "MaxQuant and MSFragger retain the user's execution skips. Andromeda (two papers) shares the MaxQuant runtime. "
        "Guppy requires compatible vendor basecalling software and signal inputs. Previously approved GATK (30 papers), "
        "FIMO (seven), SCENIC+ (six), ChimeraX (five), FINEMAP (three) and MAJIQ (two) already have scoped "
        "upstream integrations. CIBERSORTx users supply their own license. [Inventory](omics-2023-2026/tool-inventory.json)"
    )
    blocks[2:2] = [description + " " + CODE_NOTE + " [P011 evidence](destruct/PAPERS.md) · [Released-code tools](destruct/COMPANION-TOOLS.md)",
                   ACTION + " [Commands and recovery](destruct/README.md)"]
    return "\n\n".join(blocks).encode()


def show_code_observations(outputs, paper):
    """Expose the linked release evidence on the paper card and each latest catalog notice."""
    source = paper["released_code_source"]
    table_url = source["table_url"]
    link = f"[Six released-code tools]({table_url})"
    for path in META[3:7]:
        body = outputs[path].decode()
        marker = "[Command and comparison results](../../" + GUIDE + ")"
        first, found, tail = body.partition(marker)
        require(found and first.startswith("# DeStruct"), "Latest documentation notice missing")
        body = first + marker + " · " + link + tail
        if path == META[5]:
            before_paper, paper_heading, rest = body.partition("## P011: ")
            eol = "\r\n" if rest.startswith(paper["title"] + "\r\n") else "\n"
            require(paper_heading and rest.startswith(paper["title"] + eol), "P011 catalog heading changed")
            lead, found, rest = rest.partition(eol * 2 + "| Tool | How used | Evidence location |")
            require(found, "P011 primary method table missing")
            body = before_paper + paper_heading + lead + eol * 2 + CODE_NOTE + " " + link + found + rest
        outputs[path] = body.encode()
    for path in META[8:]:
        body = outputs[path].decode()
        start = body.index('<aside id="' + NOTICE + '"')
        stop = body.index("</aside>", start)
        body = body[:stop] + f' · <a data-p011-code-tools href="{table_url}">Six released-code tools</a>' + body[stop:]
        if path == META[8]:
            marker = 'Primary full text</a></p><div class="review-table">'
            require(body.count(marker) == 1, "Paper card source-link position changed")
            extra = ("${p.released_code_tools ? '" +
                     "<p class=\"released-code-tools\">Released-code observations: " +
                     "' + p.released_code_tools.map(r => esc(r.name)).join(', ') + " +
                     "' · <a href=\"' + esc(p.released_code_source.table_url) + '\">Study code and roles</a></p>' : ''}")
            body = body.replace(marker, 'Primary full text</a></p>' + extra + '<div class="review-table">')
        outputs[path] = body.encode()


def transition(study):
    from destruct_evidence import verify_evidence

    before = {name: raw_git(BASE, name) for name in [*META, SUMS, HANDOVER, previous.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in (*META[:3], META[7], previous.REGISTRY)]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor counts differ")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    evidence = verify_evidence(study)
    detail, description = evidence["qualified_scope"], evidence["summary"]
    require(isinstance(detail, str) and detail.strip() and isinstance(description, str) and description.strip(),
            "Verified scope and summary required")

    # The alignment source records the same Methods paragraph as the DeStruct paper use.
    source = json.loads(raw_git(BASE, ROLE_RECORD))["papers"]["P011"]
    pointer = source["primary"]
    paper, = (p for p in papers if p["paper_id"] == "P011")
    companion_bytes = raw_git(study, COMPANION)
    companions = json.loads(companion_bytes)
    records = companions["direct_tools"]
    require([r["id"] for r in records] == ["pandas","numpy","pyranges","statannotations","seaborn","matplotlib"],
            "Direct author-code tool observations differ")
    require(companions["paper_id"] == paper["paper_id"] and companions["paper_doi"] == paper["doi"] and
            companions["source_release"]["doi"] == "10.5281/zenodo.21725678", "Wrong release-code source")
    require(all(not r["inventory"]["p011_attributed"] for r in records), "Article and code observations overlap")
    require(all(r["scientific_role"] and r["source_spans"] and r["tested_version"] for r in records),
            "Unbound author-code tool observation")
    require("released_code_tools" not in paper and "released_code_source" not in paper,
            "Existing source-code linkage would be overwritten")
    code_url = f"https://github.com/robbyjo/OmicsMatic/blob/{study}/{COMPANION}"
    paper["released_code_tools"] = records
    paper["released_code_source"] = {"path":COMPANION, "sha256":hashlib.sha256(companion_bytes).hexdigest(),
                                     "commit":study, "url":code_url, "table_url":code_url.removesuffix(".json") + ".md"}
    use, = (u for u in paper["tools"] if u["tool_id"] == TOOL)
    review, = (r for r in ledger["reviews"] if r["tool_id"] == TOOL)
    require((paper["pmcid"], paper["doi"], paper["xml_sha256"]) ==
            (source["pmcid"], source["doi"], source["xml_sha256"]), "P011 article or full text changed")
    require((use["evidence_paragraph_index"], use["evidence_section"], use["evidence_paragraph_sha256"]) ==
            (pointer["paragraph_index"], pointer["section"], pointer["paragraph_sha256"]), "P011 paper source changed")
    require((review["pmcid"], review["doi"], review["evidence_paragraph_sha256"], review["use_summary"]) ==
            (paper["pmcid"], paper["doi"], pointer["paragraph_sha256"], use["use_summary"]), "P011 review changed")
    require(use["matched_text"] == "DeStruct" and use["version_reported_near_name"] is None,
            "P011 caller name or reported version changed")
    for row in (use, review):
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["implementation_scope_note"] = detail
        row["destruct_qualification"] = SCOPE

    tool, = (t for t in tools if t["id"] == TOOL)
    provider, = (p for p in registry if p["id"] == TOOL)
    require(tool["implementation_status"] == provider["current_coverage"] == "missing" and tool["papers"] == ["P011"],
            "Unexpected predecessor DeStruct coverage")
    for row in (provider, tool):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=detail)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=detail,
                upstream_commands=UPSTREAM, native_commands=NATIVE, public_commands=UPSTREAM + NATIVE,
                current_qualification=SCOPE, current_documentation="docs/" + GUIDE,
                paper_role_coverage={"P011":use["use_summary"]}, source_roles_reviewed=1,
                public_CLI_available=True, global_CLI_dispatch_available=True, project_adapter_available=True,
                native_workflow_available=True, validation_note=ACTION, study_validation_note=detail,
                historical_p011_joint_call="skipped", full_study_workflows_reproduced=False,
                new_scoped_integration_credit=1, new_upstream_family_credit=1, new_native_family_credit=0)
    named = {name.casefold() for t in tools for name in (t["id"], t["name"])}
    release_only = sorted(r["id"] for r in records if r["id"].casefold() not in named and r["name"].casefold() not in named)
    require(release_only == ["matplotlib","numpy","pandas","pyranges","statannotations"], "Code-only tool names changed")
    for record in records:
        require(record["inventory"]["id"] is None if record["id"] in release_only else
                record["inventory"]["id"] == "seaborn" and not record["inventory"]["p011_attributed"],
                "Released-code attribution changed")
    extension = dict(study_papers=["P011"], source=paper["released_code_source"],
                     article_named_tools=len(tools), released_code_only_names=release_only,
                     added_named_tools=len(release_only), combined_distinct_tools=len(tools) + len(release_only),
                     article_text_uses=len(ledger["reviews"]), released_code_uses=len(records),
                     combined_documented_observations=len(ledger["reviews"]) + len(records), new_family_credits=0)
    require((extension["combined_distinct_tools"], extension["combined_documented_observations"]) == (607, 3084),
            "Combined release and article-text counts differ")
    summary["released_code_extension"] = extension
    counts = Counter(t["implementation_status"] for t in tools)
    census = totals()
    summary.update(current_effective_registry=REGISTRY, destruct_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"], upstream=census["upstream"],
        scoped=census["scoped_families"], including_existing_adapters=census["scoped_families"] + counts["existing-adapter"])
    corrections = reconcile_named_coverage(tools, registry)
    require(not any(corrections["provider_fields_corrected"].values()), "Provider and inventory differ")
    require(validate(papers, tools, summary, ledger, registry) == census, "DeStruct transition count mismatch")
    scope = dict(evidence, previous_catalog=BASE, counts=census, applied_papers=["P011"], applied_labels=[TOOL],
                 new_observations=0, released_code_extension=extension, new_released_code_observations=len(records), new_released_code_family_credits=0, previous_status="missing", new_native_family_credit=0, new_upstream_family_credit=1,
                 historical_p011_joint_call="skipped", historical_workflows_reproduced=False, required_actions=ACTION)
    after = {p:encode(data) for p,data in zip([*META[:3],META[7],REGISTRY,SCOPE],
                                              [papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER] = handover(before[HANDOVER], description)
    views = {"P011":{"use_summary":use["use_summary"],
                     "primary":{"section":pointer["section"], "sha256":pointer["paragraph_sha256"]}}}
    notice = ("DeStruct joint breakpoint calling and P011 study review", HEADLINE, description,
              ACTION, GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,notice))
    show_code_observations(after, paper)
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", required=True, help="Immutable Git commit with caller and study verification evidence")
    modes = parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan", "apply", "check"):
        modes.add_argument("--" + mode, action="store_true")
    args = parser.parse_args()
    before, after = transition(args.study)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(dict(study=args.study, counts=totals(), paths=sorted(after))))
