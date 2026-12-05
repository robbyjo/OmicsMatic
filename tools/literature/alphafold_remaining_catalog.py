"""Register the remaining AlphaFold and ColabFold uses against the immutable 250-paper corpus."""

import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import alphafold_remaining_sources as sources
import bsgenome_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "2ee5e8b97c466703033ba9c216c97a7d0b1090fe"
DIR = "docs/literature/alphafold-remaining/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
GUIDE = "literature/alphafold-remaining/README.md"
HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
NOTICE = "alphafold-colabfold-source-notice"
NEW_PRIMARY = {"P001": 21, "P028": 5, "P029": 27, "P057": 21, "P201": 29}
CAPTIONS = {"P091": "Fig9", "P218": "fig1"}
COLAB_DIRECT = {"P017", "P026", "P028", "P232"}
SCOPE = "The existing lookup supports available structure models. Repeating original prediction or assembly of experimental and predicted coordinates requires the corresponding source inputs and a compatible runtime."
COLAB_SCOPE = "Four studies name ColabFold. Runtime validation requires the appropriate wrapper edition, its prediction backend and a comparable original result."


def totals():
    old = previous.totals()
    additions = len(NEW_PRIMARY) + len(CAPTIONS) + len(COLAB_DIRECT)
    return dict(
        old,
        named_labels=old["named_labels"] + 1,
        provider_definitions=old["provider_definitions"] + 1,
        observations=old["observations"] + additions,
        reviewed_uses=old["reviewed_uses"] + additions + len(sources.EXISTING),
        pending_uses=old["pending_uses"] - len(sources.EXISTING),
        missing_labels=old["missing_labels"] + 1,
    )


def review_group(papers, ledger, tool, records, paper_ids):
    tid = tool["id"]
    group = {}
    locators = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in paper_ids:
            continue
        row = records[pid]
        require(
            row["review_disposition"] == "direct",
            "A context-only source reached the reviewed catalog",
        )
        hits = [u for u in paper["tools"] if u["tool_id"] == tid]
        named = list(row["named_paragraphs"])
        caption = tid == "alphafold" and pid in CAPTIONS
        if caption:
            # Figure captions have stable XML IDs, not catalog body-paragraph indices.
            figure = next(
                a for a in row["figure_caption_anchors"] if a["xml_id"] == CAPTIONS[pid]
            )
            primary = dict(
                figure, paragraph_index=None, section=figure["label"] + " caption"
            )
            named.append(primary)
            locator = paper["fulltext_url"] + "#" + figure["xml_id"]
            kind = "primary-jats-figure-caption"
        else:
            if tid == "alphafold" and pid in sources.EXISTING:
                require(len(hits) == 1, "Expected existing AlphaFold use in " + pid)
                primary = next(
                    a
                    for a in named
                    if a["paragraph_sha256"] == hits[0]["evidence_paragraph_sha256"]
                )
                require(
                    re.search(r"alpha[\s-]*fold", primary["matched_text"], re.I)
                    is not None,
                    "Existing primary anchor no longer names AlphaFold in " + pid,
                )
            else:
                index = (
                    NEW_PRIMARY[pid]
                    if tid == "alphafold"
                    else row["primary_paragraph_index"]
                )
                primary = next(a for a in named if a["paragraph_index"] == index)
            kind = "primary-jats"
            locator = (
                paper["fulltext_url"]
                + " (article body paragraph "
                + str(primary["paragraph_index"])
                + ")"
            )
        if tid != "alphafold" or pid not in sources.EXISTING:
            require(not hits, f"{pid} already contains the proposed {tid} observation")
            hits = [
                dict(
                    tool_id=tid,
                    tool=tool["name"],
                    evidence_paragraph_sha256=primary["paragraph_sha256"],
                )
            ]
            paper["tools"].extend(hits)
        context = row.get("use_type", "original workflow")
        # Both the audit and the paper preserve the XML location and the model's attribution.
        location = dict(
            usage_context=context, evidence_source_kind=kind, evidence_locator=locator
        )
        if caption:
            location["evidence_figure_id"] = primary["xml_id"]
        hits[0].update(location)
        locators[paper["pmcid"]] = location
        group[pid] = dict(row, named_paragraphs=named)
    require(set(group) == set(paper_ids), f"Incomplete {tid} source membership")
    rendered = review_uses(papers, ledger, tid, group, SOURCE)
    for paper in papers:
        if paper["pmcid"] not in locators:
            continue
        pid = paper["paper_id"]
        use = next(u for u in paper["tools"] if u["tool_id"] == tid)
        review = next(
            r
            for r in ledger["reviews"]
            if r["pmcid"] == paper["pmcid"] and r["tool_id"] == tid
        )
        review.update(locators[paper["pmcid"]])
        for item in (use, review):
            item["source_role_qualification"] = dict(
                record=SOURCE,
                attribution=locators[paper["pmcid"]]["usage_context"],
                disposition="direct",
            )
    return rendered


def transition(cache):
    names = [*META, SUMS, previous.REGISTRY, HANDOVER]
    before = {
        p: subprocess.check_output(
            ["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT
        )
        for p in names
    }
    keys = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [
        json.loads(before[n]) for n in [*keys, previous.REGISTRY]
    ]
    require(
        validate(papers, inventory, summary, ledger, registry) == previous.totals(),
        "Previous catalog differs",
    )
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    source = sources.evaluate(cache)
    require(
        json.loads((ROOT / SOURCE).read_bytes()) == source
        and (ROOT / "docs" / GUIDE).read_bytes() == sources.guide(source).encode(),
        "Run the frozen-source review first",
    )
    alpha = next(r for r in inventory if r["id"] == "alphafold")
    require(
        set(alpha["papers"]) == set(sources.EXISTING) | sources.PRIOR_REVIEWS
        and alpha["paper_count"] == 15
        and alpha["implementation_status"] == "existing-lookup",
        "Previous AlphaFold membership or coverage differs",
    )
    require(
        not any(r["id"] == "colabfold" for r in registry + inventory),
        "ColabFold is already registered",
    )
    named = set(sources.EXISTING) | set(NEW_PRIMARY) | set(CAPTIONS)
    groups = [(alpha, review_group(papers, ledger, alpha, source["records"], named))]
    alpha_definition = next(r for r in registry if r["id"] == "alphafold")
    alpha_definition["coverage_note"] = SCOPE
    alpha.update(
        alpha_definition,
        implementation_scope=SCOPE,
        source_roles_reviewed=len(named) + len(sources.PRIOR_REVIEWS),
        papers=sorted(named | sources.PRIOR_REVIEWS),
        paper_count=len(named) + len(sources.PRIOR_REVIEWS),
        current_documentation="docs/" + GUIDE,
    )
    alpha["additional_source_role_qualifications"].append(SOURCE)
    definition = dict(
        id="colabfold",
        name="ColabFold",
        pattern=r"(?<![A-Za-z0-9_])Colab[\s_-]*Fold(?![A-Za-z0-9_])",
        role="Protein structure prediction workflow",
        current_coverage="missing",
        existing_source=None,
        coverage_note=COLAB_SCOPE,
    )
    registry.append(definition)
    colab = dict(
        definition,
        papers=sorted(COLAB_DIRECT),
        paper_count=len(COLAB_DIRECT),
        implementation_status="missing",
        implementation_source=None,
        implementation_scope=COLAB_SCOPE,
        validation_note="Primary source roles are reviewed. ColabFold remains pending runtime qualification.",
        current_documentation="docs/" + GUIDE,
        source_role_qualification=SOURCE,
        source_roles_reviewed=len(COLAB_DIRECT),
    )
    inventory.append(colab)
    require(
        {
            p
            for p, v in source["colabfold_records"].items()
            if v["review_disposition"] == "direct"
        }
        == COLAB_DIRECT,
        "ColabFold direct source attributions differ",
    )
    groups.append(
        (
            colab,
            review_group(
                papers, ledger, colab, source["colabfold_records"], COLAB_DIRECT
            ),
        )
    )
    observed = sum(len(p["tools"]) for p in papers)
    summary.update(
        paper_tool_observations=observed,
        distinct_named_tools=len(inventory),
        reviewed_tool_uses=len(ledger["reviews"]),
        pending_tool_use_reviews=observed - len(ledger["reviews"]),
        current_effective_registry=REGISTRY,
        alphafold_colabfold_study_roles=SOURCE,
        implementation_status_counts=dict(
            Counter(t["implementation_status"] for t in inventory)
        ),
    )
    expected = totals()
    require(
        validate(papers, inventory, summary, ledger, registry) == expected,
        "Catalog totals differ",
    )
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    for tool in (alpha, colab):
        membership = sorted(
            p["paper_id"]
            for p in papers
            if any(r["tool_id"] == tool["id"] for r in p["tools"])
        )
        reviewed = {r["pmcid"] for r in ledger["reviews"] if r["tool_id"] == tool["id"]}
        require(
            membership == tool["papers"]
            and len(reviewed)
            == len(membership)
            == tool["paper_count"]
            == tool["source_roles_reviewed"],
            "Membership or review ledger differs for " + tool["id"],
        )
    after = {
        n: encode(v)
        for n, v in zip(
            [*keys, REGISTRY], (papers, inventory, summary, ledger, registry)
        )
    }
    notice = (
        "AlphaFold model sources and ColabFold workflows",
        f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
        f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
        f"{expected['observations']:,} paper–tool observations reviewed · {expected['pending_uses']} pending · "
        f"{expected['missing_labels']} missing labels",
        "The review added seven AlphaFold observations, including two reported in figure captions, and identified four direct ColabFold uses.",
        "Check whether the paper used an archived structure, an original prediction, or a model of unspecified origin. ColabFold remains pending runtime validation.",
        GUIDE,
        NOTICE,
        "bsgenome-native-notice",
    )
    after.update(
        publish_review_views(
            before,
            META,
            papers,
            inventory,
            summary,
            groups,
            None,
            notice,
            guide_label="Study roles and primary source evidence",
        )
    )
    # The reviewed batch contains 17 AlphaFold records. The plan includes five earlier reviews as well.
    plan, n = re.subn(
        r"(?m)^\| AlphaFold \| 17 \|", "| AlphaFold | 22 |", after[META[6]].decode()
    )
    require(n == 1, "Expected one AlphaFold implementation plan entry")
    after[META[6]] = plan.encode()
    handover = before[HANDOVER].decode()
    for old, new in [
        (
            "Of 2,838 paper–tool observations, 2,768 have individually reviewed sources and 70 await review.",
            "Of 2,849 paper–tool observations, 2,789 have individually reviewed sources and 60 await review.",
        ),
        (
            "491 named tools, including 193 missing labels.",
            "492 named tools, including 194 missing labels.",
        ),
        (
            "[Effective registry](bsgenome/REGISTRY.json)",
            "[Effective registry](alphafold-remaining/REGISTRY.json)",
        ),
    ]:
        require(handover.count(old) == 1, "Handover baseline changed")
        handover = handover.replace(old, new)
    h = "\n\nThe Java BigWig converter"
    require(handover.count(h) == 1, "Handover insertion point changed")
    handover = handover.replace(
        h,
        "\n\nAll 22 AlphaFold paper uses have reviewed original sources. Seven were previously absent, including two figure-caption attributions. Four papers used ColabFold, which remains pending runtime validation. [Source review](alphafold-remaining/README.md)"
        + h,
    )
    after[HANDOVER] = handover.encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    base, changed = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, base, changed, args.apply)
    print(json.dumps(totals(), indent=2))
