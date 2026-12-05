"""Rebuild the reviewed human genetics and comparative genomics tool records."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import snapatac2_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "234940a89785442b22e4e84b4b9beddf18d1c5f8"
REGISTRY = prior.REGISTRY
DIR = "docs/literature/genetics-tool-roles/"
SOURCE = DIR + "SOURCE-ROLES.json"
GUIDE = "literature/genetics-tool-roles/README.md"
NOTICE = "genetics-tool-roles-notice"

# The first index in each list is the primary source, followed by supporting passages.
REVIEW = {
    ("P036", "nanoseq"): (
        [62,51], "242bacbfb392f90a7ce5fc818ee66e817cc956aa55ddea72122d5fd35e538c81",
        "3.5.5", "Somatic variant calling from duplex reads",
        "The cancerit NanoSeq 3.5.5 pipeline called somatic variants in normal tissues of "
        "individuals exposed to cancer treatment. Whole-genome sequence or a separate NanoSeq "
        "sample from the same individual supplied the normal control."),
    ("P066", "plotsr"): (
        [29], "321b6f816decf1b2f9d2968aad6b95ffc270a9fbafb240721f5750acd6079309",
        None, "Visualization of assembly rearrangements",
        "The authors plotted SyRI structural rearrangements with plotsr after aligning the 22 "
        "primary autosomal scaffolds of Nearctic Myotis assemblies using minimap2."),
    ("P098", "david"): (
        [40,6,16], "94ca88a94557e0045fa60b449aabf43e5bb1aa963eccb6ca63a56020ce1f7df2",
        "6.8", "Functional annotation of genes with bivalent enhancers",
        "DAVID 6.8 grouped enriched Gene Ontology biological-process terms for 666 Group 4 "
        "medulloblastoma genes with bivalent enhancers. The authors ranked the clusters, displayed "
        "the top ten and followed expression of the resulting neurogenesis genes after KDM2B "
        "inhibition."),
    ("P103", "david"): (
        [83,17], "a50368fc8e09d8f3645332ce9397d5a768dc667b2e15da631aa78eeb2e20e45e",
        None, "Gene Ontology enrichment in developmental disorders",
        "The authors used DAVID to identify molecular-function and biological-process terms "
        "enriched in known developmental-disorder genes relative to other genes. They retained "
        "terms with adjusted P < 0.05 present in at least 10% of known genes and compared 123 novel "
        "candidates against them."),
    ("P103", "popeve"): (
        [34,6,14,65,76,95], "5a9833fded2c1b18b063e6fdb20819a30a83325594aa445b363430bb97c1946b",
        None, "Proteome-wide prioritization of human missense variants",
        "The authors calibrated EVE and ESM-1v missense scores against human population variation "
        "to compare variant severity across proteins. They used popEVE scores in per-variant and "
        "gene-level analyses of de novo variants in severe developmental disorders and reported 123 "
        "novel candidate genes."),
    ("P109", "plotsr"): (
        [29], "a4b448dd307024e948455a6010c45b4fc6f0729cb1a5fca72fc654544bfc2e31",
        "1.0.0", "Visualization of grape haplotype alignments",
        "The authors used plotsr 1.0.0 to visualize the haplotype alignments from SyRI 1.6.3 in a "
        "comparative analysis of grape assemblies."),
    ("P111", "nanoseq"): (
        [40,15], "cbc348603160ad8d19a9d54063430d1a44ca08228e941a1b3cc6a4afa19aa7f3",
        None, "Somatic variant calling in normal esophagus",
        "The authors used NanoSeq duplex reads to call somatic single-nucleotide variants and "
        "indels in normal esophageal tissue. Matched muscle whole-genome sequence supplied the "
        "germline control. They retained variants that passed all calling filters."),
    ("P147", "ltpi"): (
        [99, 43, 28], "6ce01a6649fbd01683e64a254710bd6df06f673ba0f415d4a6ddbe1f004f8b1e",
        None, "Estimating genetic liability from clinical phenotypes",
        "LTPI estimated posterior genetic liability from electronic health record phenotypes. The "
        "authors evaluated chronic kidney disease prediction in eMERGE and used LTPI scores as "
        "phenotypes for nine UK Biobank disease GWAS, selecting up to 30 binary and 20 quantitative "
        "traits. REGENIE performed the association tests."),
    ("P177", "temr"): (
        [24,31], "b930ecf60f60092698f5d80156185354b6d51eb644d7d9f4ed2b989b8a45e7ae",
        None, "Cross-ancestry Mendelian randomization",
        "The authors applied TEMR to estimate effects of 16 biomarkers with at least two genetic "
        "instruments on five disease outcomes. They used European summary statistics to inform "
        "estimates in East Asian, African and Hispanic/Latino populations."),
    ("P205", "discodivas"): (
        [34, 42, 43], "f23ad7cd9a0b94194f141ec6deefaa7086444b2cd5ad1d6ed8dce348e18c618a",
        None, "Interpolating ancestry-specific polygenic scores",
        "DiscoDivas interpolated polygenic scores that had been fine-tuned in different ancestry "
        "groups, using distances based on 1000 Genomes principal components. The authors evaluated "
        "seven quantitative UK Biobank traits and used All of Us for fine-tuning and UK Biobank and "
        "Mass General Brigham for testing coronary artery disease and type 2 diabetes."),
    ("P212", "apex"): (
        [12,10,11,13,14,15], "1ef04c91da4e55fe4f79dbae256900aae409c1d011cf5e3cb405ba602ba104dd",
        None, "Skeletal-muscle eQTL mapping and conditional meta-analysis",
        "APEX mapped eQTLs separately in GTEx and FUSION muscle, using eGene counts to select 40 "
        "and 20 PEER factors, respectively. It combined the studies and identified distinct signals "
        "using fixed-effect stepwise conditional analysis at P ≤ 10⁻⁵. Apex2R supplied isolated "
        "signal statistics for multi-signal genes."),
}
SPARK_CONTEXTS = {
    "P031": ([64], "Tecan instrument"),
    "P049": ([59], "Tecan instrument"),
    "P052": ([74], "funding program"),
    "P103": ([22, 27], "SFARI SPARK autism research cohort"),
    "P113": ([72], "Tecan instrument"),
}
SPARK = re.compile(r"(?<![A-Za-z0-9_])SPARK(?:[- ]X)?(?![A-Za-z0-9_])", re.I)


def totals():
    counts = prior.totals()
    return dict(counts, named_labels=counts["named_labels"] - 1, observations=counts["observations"] - 1,
                reviewed_uses=counts["reviewed_uses"] + len(REVIEW), pending_uses=counts["pending_uses"] - len(REVIEW) - 1,
                missing_labels=counts["missing_labels"] - 1)


def baseline(name):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)


def evidence(row):
    return dict(paragraph_index=row["paragraph_index"], section=row["section"],
                paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())


def sources(papers, inventory, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    reviewed, excluded = {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Full-text identity changed for " + pid)
        body = {r["paragraph_index"]: r for r in paragraphs(ET.fromstring(raw))}
        spark_hits = [i for i, row in body.items() if SPARK.search(row["match_text"])]
        expected, meaning = SPARK_CONTEXTS.get(pid, ([], None))
        require(spark_hits == expected, "Review SPARK contexts in " + pid)
        if spark_hits:
            excluded[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                                 meaning=meaning, paragraphs=[evidence(body[i]) for i in spark_hits])
        for (study, key), (indices, digest, version, role, summary) in REVIEW.items():
            if study != pid:
                continue
            row = body[indices[0]]
            primary = evidence(row)
            match = re.search(inventory[key]["pattern"], row["match_text"], re.I)
            require(match and primary["paragraph_sha256"] == digest, "Review primary paragraph in " + pid + "/" + key)
            primary["matched_text"] = match.group()
            reviewed.setdefault(key, {})[pid] = dict(
                doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"], primary=primary,
                supporting=[evidence(body[i]) for i in indices[1:]], role=role, use_summary=summary, version_reported=version)
    require(excluded.keys() == SPARK_CONTEXTS.keys(), "Missing exclusion context")
    return reviewed, excluded


def make_guide(reviewed, inventory):
    rows = ["# Software roles in human genetics and comparative genomics", "",
            "These eleven paper–tool records link the authors’ analyses to specific primary-source paragraphs. "
            "The full evidence includes section names, versions reported in the methods and paragraph checksums. "
            "[Source evidence](SOURCE-ROLES.json)", "",
            "| Paper | Tool | Version in the article | How the authors used it |",
            "|---|---|---|---|"]
    for pid, key in REVIEW:
        role = reviewed[key][pid]
        rows.append(f"| [{pid}](https://doi.org/{role['doi']}) | {inventory[key]['name']} | "
                    f"{role['version_reported'] or 'Unreported'} | {role['use_summary']} |")
    rows.extend(["", "## Software versions and implementation status", "",
                 "The popEVE article links its archived v1.0.0 source release. The Methods do not pin a runtime release. "
                 "[Archived source](https://doi.org/10.5281/zenodo.17055823)", "",
                 "DAVID has related enrichment methods in Java. Its clustering and numerical behavior still need "
                 "comparison with the paper-era service. The other seven software families in this review have pending implementations. "
                 "[Implementation inventory](../omics-2023-2026/implementation-plan.md)", "",
                 "## SPARK name correction", "",
                 "In P103, SPARK identifies the SFARI autism research cohort that contributed de novo variants. "
                 "The remaining SPARK mentions in the 250 articles refer to Tecan instruments or a funding program. "
                 "The evidence record retains all six paragraphs and their meanings. "
                 "[P103 primary source](https://doi.org/10.1038/s41588-025-02400-1) · [Exclusion evidence](SOURCE-ROLES.json)", ""])
    return "\n".join(rows).encode()


def transition(cache):
    before = {n: baseline(n) for n in [*META, REGISTRY, SUMS, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Predecessor census differs")
    inventory = {t["id"]: t for t in tools}
    reviewed, excluded = sources(papers, inventory, cache)
    old_reviews = {(r["pmcid"], r["tool_id"]) for r in ledger["reviews"]}
    by_paper = {p["paper_id"]: p for p in papers}
    groups = []
    for key, roles in reviewed.items():
        tool = inventory[key]
        require(set(tool["papers"]) == roles.keys(), "Paper coverage changed for " + key)
        groups.append((tool, roles))
        tool.update(source_role_qualification=SOURCE, source_roles_reviewed=len(roles))
        for pid, role in roles.items():
            p = by_paper[pid]
            obs, = [o for o in p["tools"] if o["tool_id"] == key]
            primary = role["primary"]
            require((p["pmcid"], key) not in old_reviews, "Duplicate scientific review")
            fields = dict(analysis_role=role["role"], use_summary=role["use_summary"],
                          implementation_scope_note=tool["implementation_scope"], matched_text=primary["matched_text"],
                          evidence_paragraph_index=primary["paragraph_index"], evidence_paragraph_sha256=primary["paragraph_sha256"],
                          evidence_section=primary["section"], evidence_locator=f"{p['fulltext_url']} (section: {primary['section']})",
                          source_role_qualification=dict(record=SOURCE, attribution="individually reviewed primary study"))
            obs.update(fields, review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                       evidence_selection="individually-reviewed-paragraph", version_reported_near_name=role["version_reported"])
            ledger["reviews"].append(dict(pmcid=p["pmcid"], doi=p["doi"], tool_id=key,
                                          version_reported=role["version_reported"], **fields))
    paper = by_paper["P103"]
    incorrect, = [o for o in paper["tools"] if o["tool_id"] == "spark"]
    require(inventory["spark"]["papers"] == ["P103"] and (paper["pmcid"], "spark") not in old_reviews and
            incorrect["evidence_paragraph_sha256"] == excluded["P103"]["paragraphs"][0]["paragraph_sha256"],
            "Existing SPARK observation differs")
    paper["tools"].remove(incorrect)
    tools.remove(inventory["spark"])

    expected = totals()
    summary.update(distinct_named_tools=len(tools), paper_tool_observations=expected["observations"],
                   reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=expected["pending_uses"],
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)),
                   genetics_tool_source_roles=SOURCE)
    require(validate(papers, tools, summary, ledger, registry) == expected, "Review census differs")
    after = {n: encode(v) for n, v in zip(keys, [papers, tools, summary, ledger])}
    reviewed["popeve"]["P103"]["archived_source"] = dict(version="v1.0.0", doi="10.5281/zenodo.17055823",
                                                   provenance="Article code availability and archival DOI metadata")
    after[SOURCE] = encode(dict(frozen_papers=len(papers), roles=reviewed,
                                exclusions=dict(spark=dict(contexts=excluded, removed_observation=incorrect))))
    after[DIR + "README.md"] = make_guide(reviewed, inventory)
    views = dict(before)
    for n in (META[5], META[6]):
        views[n], count = re.subn(rb"(?m)^\| SPARK \|[^\r\n]*\r?\n", b"", before[n])
        require(count == 1, "Ambiguous SPARK table row")
    counts = (f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} paper–tool uses reviewed · {expected['pending_uses']} pending "
              f"· {expected['missing_labels']} missing labels")
    notice = ("Genetics and comparative genomics software", counts, "Eleven software uses now have individually reviewed methods. "
              "In P103, SPARK denotes the autism research cohort.", "Check the paper version and the implementation status "
              "before running a workflow. DAVID's numerical equivalence remains open.", GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(views, META, papers, tools, summary, groups, None, notice, guide_label="Reviewed paper uses"))
    text = before[HANDOVER].decode()
    for old, new in [("2,883 paper", "2,882 paper"), ("2,841 have", "2,852 have"), ("42 await review", "30 await review"),
                     ("512 named tools", "511 named tools"), ("204 missing labels", "203 missing labels")]:
        require(text.count(old) == 1, "Unexpected handover census")
        text = text.replace(old, new)
    heading, census, following = text.split("\n\n", 2)
    after[HANDOVER] = (heading + "\n\n" + census + "\n\nEleven additional uses have source-reviewed methods. P103 used "
                       "the SFARI SPARK cohort. The named software inventory incorporates that correction. "
                       "[Reviewed roles and source links](genetics-tool-roles/README.md)\n\n" + following).encode()
    anchor = "Compare the three adipose cohorts against Table S1."
    require(after[HANDOVER].count(anchor.encode()) == 1, "Missing CELLECT handover")
    priorities = (" Start with the 11 KOBS cell types for waist-to-hip ratio adjusted for BMI, verify the gene "
                  "identifier mapping, and compare the reported coefficient, standard error and P value. "
                  "Among the 30 uses awaiting source review, prioritize P153 scE2G for its public fine-mapped GWAS "
                  "benchmark and P032 MSstats for its public proteomics measurements. "
                  "[scE2G benchmark](https://github.com/EngreitzLab/GWAS_E2G_benchmarking) · "
                  "[P032 study code](https://doi.org/10.5281/zenodo.13924126)")
    end_links = b"[Study evidence](snapatac2/STUDIES.md)"
    require(after[HANDOVER].count(end_links) == 1, "Missing SnapATAC2 links")
    after[HANDOVER] = after[HANDOVER].replace(end_links, end_links + b"\n\n" + priorities.lstrip().encode())
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    if args.apply:
        (ROOT / DIR).mkdir(parents=True, exist_ok=True)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
