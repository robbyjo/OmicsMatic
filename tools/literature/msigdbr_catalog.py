"""Register four human msigdbr uses and qualify the 7.5.1 native membership lookup."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import ancibd_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "2f6812f7a7ca269e76892c19d9798e8c48279f90"
DIR = "docs/literature/msigdbr/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
QUAL = DIR + "ORIGINAL-COMPARISON.json"
CODE_REFERENCES = DIR + "STUDY-CODE-REFERENCES.json"
NOTICE = "msigdbr-human-collections-notice"
GUIDE = "literature/msigdbr/STUDY-ROLES.md"
ENTRY = "src/main/java/org/jlinalg/cli/MsigdbrCli.java"
HANDOVER = previous.HANDOVER
PATTERN = r"\bmsigdbr\b"
SCOPE = ("Retrieve ordered human MSigDB 7.5.1 gene-set membership and annotations from the release tables, "
         "including selection by collection and full or abbreviated subcollection.")
ROLES = {
    "P020": dict(primary=34, anchor="1c7938d0d0b5f112763d04ec607b889c54236029a010d01a90bce32ea7b1ae2d",
        role="Supply Hallmark memberships for bulk breast-tumour RNA enrichment",
        use_summary="The study obtained Hallmark gene sets with msigdbr 7.5.1 for clusterProfiler GSEA on ranked human MCF7 xenograft expression changes. The GR and PR activity signatures came from separate sources.",
        scope="The manuscript specifies Hallmark and aligns to the human reference. It leaves the species argument and membership identifier column unspecified.",
        collections=["H"], species_evidence="Human gene expression and reference in the Methods. The R argument is unspecified.",
        member_identifier="unspecified", downstream="clusterProfiler 3.18.1"),
    "P032": dict(primary=42, anchor="57a1e150ea166e83ace8561535c39aa4873586c63d01852034497e705f0ec51c",
        role="Supply all human gene sets for bulk T-cell enrichment",
        use_summary="The authors retrieved all human sets with msigdbr 7.5.1 and selected gs_name and gene_symbol for clusterProfiler GSEA in two conditions. Figure 5e names the MYC_UP.V1_UP set.",
        scope="The deposited R code confirms the accession, species and identifier selection. PathfindR used a separate collection choice. Enrichment statistics depend on the study's ranked expression inputs.",
        collections=["all"], species_evidence="Homo sapiens specified in both article and author code.", member_identifier="gene_symbol",
        downstream="clusterProfiler 4.10.1", additional_evidence=["10.5281/zenodo.13924126"],
        script="Statistical_analyses/10_GSEA_analysis_MED12_KO.R", lines=[35, 41]),
    "P051": dict(primary=125, anchor="bec1846bfc12fadcd443b504d666855a1fd4ae383c015b25070715f0345b6857",
        role="Supply Hallmark and cell-type gene sets for human lung spatial analysis",
        use_summary="The authors retrieved human Hallmark and C8 gene sets with msigdbr 7.5.1, selecting adult lung cell-type signatures and excluding fetal profiles before AUCell scoring.",
        scope="The source reports the H and C8 collections and the adult-lung selection criteria. Exact accepted signatures and the filtering expression are unspecified.",
        collections=["H", "C8"], species_evidence="The human lung spatial Methods explicitly specify Homo sapiens.",
        member_identifier="unspecified", downstream="AUCell 1.28.0"),
    "P092": dict(primary=48, anchor="61db715889506dd6403ae68ec43223e09a9c086d638a6fb406bd71856414d801",
        role="Supply three human collections for intestinal chromatin-topic enrichment",
        use_summary="The authors retrieved H, C2 and C5 with msigdbr 7.5.1. Their code selected gs_name and entrez_gene as TERM2GENE for clusterProfiler GSEA of topic-specific gene scores.",
        scope="The executed helper loops over three human collections. The input ranks come from weighted topic accessibility scores and their L2 normalization.",
        collections=["H", "C2", "C5"], species_evidence="Homo sapiens is explicit in the deposited helper.",
        member_identifier="entrez_gene", downstream="clusterProfiler GSEA", additional_evidence=["10.5281/zenodo.21508422"],
        script="Crohns-Disease-scATAC-seq-Analysis-main/21helper scripts/deg_dep_utils.R", lines=[36, 46]),
}


def totals():
    old = previous.totals()
    return dict(old, observations=old["observations"] + 4, reviewed_uses=old["reviewed_uses"] + 4,
                named_labels=old["named_labels"] + 1, provider_definitions=old["provider_definitions"] + 1,
                native=old["native"] + 1, scoped_families=old["scoped_families"] + 1)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    found = {}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Changed XML: " + p["paper_id"])
        for row in paragraphs(ET.fromstring(raw)):
            match = re.search(PATTERN, row["match_text"], re.I)
            if match is None:
                continue
            pid = p["paper_id"]
            require(pid in ROLES and pid not in found, "Unexpected named paragraph: " + pid)
            role = ROLES[pid]
            digest = hashlib.sha256(row["text"].encode()).hexdigest()
            require(row["paragraph_index"] == role["primary"] and digest == role["anchor"]
                    and "7.5.1" in row["text"], "Changed package source in " + pid)
            anchor = dict(paragraph_index=row["paragraph_index"], section=row["section"], paragraph_sha256=digest, matched_text=match[0])
            found[pid] = dict(pmcid=p["pmcid"], doi=p["doi"], xml_sha256=p["xml_sha256"], review_disposition="direct",
                              version_reported="7.5.1", species="Homo sapiens", named_paragraphs=[anchor],
                              primary_paragraph_index=role["primary"],
                              **{k: v for k, v in role.items() if k not in ("primary", "anchor")})
    require(set(found) == set(ROLES), "Named papers differ")
    record = json.loads((ROOT / CODE_REFERENCES).read_bytes())
    for pid in ("P032", "P092"):
        obj, = [v for v in record["objects"] if v["archive_member"] == ROLES[pid]["script"]]
        require(obj["paper"] == pid and obj["source_doi"] in ROLES[pid]["additional_evidence"]
                and obj["full_generation_readback_verified"], "Changed primary code input")
        found[pid]["study_code_reference"] = dict(receipt=CODE_REFERENCES, archive_member=obj["archive_member"], sha256=obj["sha256"])
    return dict(checked_papers=len(papers), full_cohort_census=["msigdbr"], pattern=PATTERN, roles={"msigdbr": found})


def verify_controls():
    data = json.loads((ROOT / QUAL).read_bytes())
    require(data["package"] == "msigdbr" and data["release"] == "7.5.1" and data["species"] == "Homo sapiens"
            and data["sort_locale"] == "C" and re.fullmatch("[0-9a-f]{64}", data["jar_sha256"]), "Release or species changed")
    build = json.loads((ROOT / DIR / "BUILD.json").read_bytes())
    require(build["packaged_jar_sha256"] == data["jar_sha256"]
            and build["archive_sha256"] == "dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca",
            "The original and packaged claims use different source or JAR versions")
    cases = data["cases"]
    good = ("all", "H", "C8", "C2", "C5", "full_bp", "short_bp", "across_bp")
    require(set(cases) == set(good) | {"bad_category", "bad_subcategory"}, "Control scope changed")
    for name in good:
        case = cases[name]
        require(case["all_bytes_match"] and case["rows"] > 0 and case["columns"] == 15 and case["bytes"] > 0
                and re.fullmatch("[0-9a-f]{64}", case["sha256"]), "Native output differs for " + name)
    require(len({cases[n]["sha256"] for n in ("full_bp", "short_bp", "across_bp")}) == 1, "Subcollection resolution differs")
    for n in ("bad_category", "bad_subcategory"):
        require(cases[n]["native_exit"] == 2 and cases[n]["result_absent"] and cases[n]["original_error"],
                "Input rejection differs: " + n)
    return data


def transition(cache):
    verify_controls()
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Catalog predecessor differs")
    require(not any(re.fullmatch(PATTERN, t[k], re.I) for t in registry + tools for k in ("name", "id")),
            "Prior provider already covers msigdbr")
    source = census(papers, cache)
    records = source["roles"]["msigdbr"]
    definition = dict(id="msigdbr", name="msigdbr", pattern=PATTERN, role="Supply MSigDB gene-set memberships by organism and collection",
                      current_coverage="native-subset-validated", existing_source=ENTRY, coverage_note=SCOPE)
    registry.append(definition)
    item = dict(definition, papers=sorted(records), paper_count=len(records), implementation_status=definition["current_coverage"],
                implementation_source=ENTRY, implementation_scope=SCOPE, source_roles_reviewed=len(records),
                source_role_qualification=SOURCE, current_qualification=QUAL, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                public_CLI_available=True, global_CLI_dispatch_available=True,
                validation_note="The complete human 7.5.1 table and seven valid collection selections matched the original R output. Two invalid selections returned errors.")
    tools.append(item)
    for p in papers:
        pid = p["paper_id"]
        if pid not in records:
            continue
        role = records[pid]
        anchor, = role["named_paragraphs"]
        p["tools"].append(dict(tool_id="msigdbr", tool="msigdbr", evidence_paragraph_sha256=anchor["paragraph_sha256"],
            usage_context="gene-set-membership-retrieval", evidence_source_kind="primary-jats",
            evidence_locator=p["fulltext_url"] + " (article body paragraph " + str(anchor["paragraph_index"]) + ")"))
    rendered = review_uses(papers, ledger, "msigdbr", records, SOURCE)
    for p in papers:
        if p["paper_id"] in records:
            use = next(u for u in p["tools"] if u["tool_id"] == "msigdbr")
            review = next(r for r in ledger["reviews"] if r["tool_id"] == "msigdbr" and r["pmcid"] == p["pmcid"])
            review.update({k: use[k] for k in ("evidence_source_kind", "evidence_locator", "usage_context")})
            if "study_code_reference" in records[p["paper_id"]]:
                for v in (review, use):
                    v["additional_study_evidence"] = CODE_REFERENCES
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, distinct_named_tools=len(tools), implementation_status_counts=dict(counts),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers), reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=expected["pending_uses"], msigdbr_human_qualification=QUAL, msigdbr_paper_roles=SOURCE)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                               including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated counts differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY, SOURCE], [papers, tools, summary, ledger, registry, source])}
    notice = ("Human gene-set memberships from msigdbr 7.5.1",
              f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "Four studies retrieved human reference memberships for enrichment or scoring. The authors' scripts document separate uses of gene symbols and Entrez identifiers.",
              "Restore the 7.5.1 reference and choose the collection and gene identifier used in your study. The native command returns memberships. Enrichment and signature scoring have separate inputs and settings.",
              GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, rendered)], None, notice, guide_label="Study roles, reference and comparisons"))
    handover = before[HANDOVER].decode()
    for old, new in [("**278 tool families**", "**279 tool families**"), ("57 native Java families", "58 native Java families"),
                     ("2,858 paper–tool observations, 2,800", "2,862 paper–tool observations, 2,804"),
                     ("500 named tools", "501 named tools"),
                     ("[Effective registry](ancibd/REGISTRY.json)", "[Effective registry](msigdbr/REGISTRY.json)"),
                     ("[Tool roles and outstanding integrations](ancibd/STUDY-ROLES.md)", "[Tool roles and outstanding integrations](ancibd/STUDY-ROLES.md) · [P071 published figure check](ancibd/P071.md)"),
                     ("[TCGA archive](corto/TCGA-RESULTS-GCS.json)", "[Corto command and adrenal study](../corto-ssgsea.md) · [TCGA archive](corto/TCGA-RESULTS-GCS.json)"),
                     ("\n\nancIBD 0.5 passed", "\n\nThe native msigdbr 7.5.1 command matched the complete original human membership table and study-relevant collection selections. Four papers used this release. [Command](msigdbr/NATIVE.md) · [Original comparison](msigdbr/ORIGINAL-COMPARISON.json) · [Study roles and references](msigdbr/STUDY-ROLES.md)\n\nancIBD 0.5 passed")]:
        require(handover.count(old) == 1, "Handover predecessor differs")
        handover = handover.replace(old, new)
    marker = "\n\nThe native msigdbr 7.5.1 command"
    require(handover.count(marker) == 1, "Handover priority insertion point differs")
    # Support both the original baseline and the published first msigdbr handover.
    if (ROOT / HANDOVER).read_bytes() == handover.encode():
        before[HANDOVER] = handover.encode()
    priority = ("Validate the igraph operations reported in P055, P100 and P051 against the available study inputs. "
                "[Next priority and replay limits](igraph/NEXT.md)")
    after[HANDOVER] = handover.replace(marker, "\n\n" + priority + marker).encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
