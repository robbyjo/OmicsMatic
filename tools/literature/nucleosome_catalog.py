"""Rebuild the source reviews for five papers on chromatin, proteomics and skin mutations."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import lava_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "2344ac6dc47ad7a2d02a3f5030770052acafaa7d"
REGISTRY = "docs/literature/nucleosome-study/REGISTRY.json"
SOURCE = "docs/literature/nucleosome-study/SOURCE-ROLES.json"
GUIDE = "nucleosome-study-tools.md"
NOTICE = "nucleosome-study-tools-notice"
NEW = {
    "biostrings": ("Biostrings", r"\bBiostrings\b", "Sequence and motif matrix operations in Bioconductor"),
    "seqpattern": ("seqPattern", r"\bseqPattern\b", "Count and plot motif occurrences around genomic features"),
    "bsgenome": ("BSgenome", r"\bBSgenomes?\b", "Supply reference genomes and genomic sequence for Bioconductor analyses"),
}
# Each primary paragraph identifies the catalog row. Other matching paragraphs remain in the record.
ROLES = {
    ("ucsc-bigwigtowig", "P013"): (94, None, "Convert normalized signal tracks to WIG",
        "The study converted RPGC-normalized ChIP-seq and ATAC-seq bigWigs to WIG before wig2bed and BEDOPS quantified signal under peak summits.",
        "Conversion acts on the supplied track. bamCoverage supplied normalization and bedmap performed interval quantification."),
    ("iranges", "P013"): (109, None, "Expand nucleosome dyads into sequence and plotting windows",
        "IRanges extended one-base dyads to 160-base fragments and supplied the symmetric windows used for heat maps and motif-position density plots.",
        "The reported window widths depend on the figure and analysis."),
    ("alphafold", "P013"): (124, None, "Predict a human transcription-factor complex with AlphaFold-Multimer",
        "The authors used the COSMIC2 portal and AlphaFold-Multimer to predict a complex from the DNA-binding domains of MYC, MAX and TFAP2C. PyMOL aligned the model to an experimental structure.",
        "The current project lookup retrieves precomputed structures. The study's multimer prediction requires separate execution."),
    ("fithichip", "P013"): (117, None, "Call Micro-C contacts between transcription-factor binding sites",
        "FitHiChIP used Micro-C contact matrices and MACS2 broad peaks to call significant loops. The authors specified 1-kb bins, a 1-kb to 2-Mb distance range, coverage-bias regression, merged interactions and a 0.01 q-value.",
        "Retain the authors' contact matrix, peaks and FitHiChIP configuration for a loop-calling comparison."),
    ("biostrings", "P013"): (109, None, "Reverse-complement motif matrices for strand-specific analysis",
        "Biostrings reverseComplement supplied reverse-orientation position-weight matrices for motif counting and the strand-resolved heat maps around nucleosome dyads.",
        "The source identifies a matrix operation. Motif scanning, smoothing and plotting used other packages."),
    ("biostrings", "P097"): (43, "2.60.2", "Align measured peptides to their protein sequences",
        "After DIA-NN quantification, the authors used Biostrings to align peptides to their corresponding protein sequences and related peptide coverage to detection rates across samples.",
        "The paper identifies Biostrings 2.60.2 and the alignment objective. It leaves the specific alignment function and settings unspecified."),
    ("seqpattern", "P013"): (109, None, "Count motif hits and plot their positions near bound nucleosomes",
        "seqPattern motifScanHits counted strand-specific motif hits; plotMotifOccurrenceAverage summarized their positions for both single nucleosomes and nucleosome arrays.",
        "The paper uses distinct match thresholds and smoothing settings for mononucleosomes and arrays."),
    ("bsgenome", "P013"): (109, None, "Retrieve positive-strand reference sequences for nucleosome ranges",
        "The authors used getSeq on the positive strand of the extended nucleosome ranges to supply sequences for strand-specific motif analysis.",
        "The paper spells the resource BSgenomes. The reference sequence is separate from the PWM scan."),
    ("bsgenome", "P051"): (100, None, "Supply the mouse mm10 sequence reference for motif analysis",
        "BSgenome.Mmusculus.UCSC.mm10 supplied the reference for peak motif annotation and the chromVAR calculation of per-cell transcription-factor activity.",
        "The motif collection came from JASPAR2020. The 1.28.0 version in paragraph 101 belongs to chromVAR."),
    ("bsgenome", "P139"): (62, "1.4.3", "Supply the hg19 reference for comparing enhancer pairs within domains",
        "The authors described bringing ENCODE GM12878 domain coordinates onto hg19 and named BSgenome.Hsapiens.UCSC.hg19 1.4.3 as the genome reference for comparing domain membership.",
        "Version 1.4.3 identifies the genome data package. The paper does not identify BSgenome as the coordinate-liftover engine."),
    ("bsgenome", "P146"): (52, "1.60.0", "Supply sequence context for the psoralen mutation spectrum",
        "The authors used BSgenome 1.60.0 with MutationalPatterns 3.4.0 to visualize trinucleotide and pentanucleotide mutation spectra associated with psoralen exposure.",
        "The separately described transcriptional strand-bias tests used MutationalPatterns and TxDb gene annotations."),
}


def totals():
    old = previous.totals()
    return dict(old, observations=old["observations"] + 7, reviewed_uses=old["reviewed_uses"] + 11,
                pending_uses=old["pending_uses"] - 4, provider_definitions=old["provider_definitions"] + 3,
                named_labels=old["named_labels"] + 3, missing_labels=old["missing_labels"] + 3)


def census(papers, cache, selected):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    patterns = {tid: re.compile(tool["pattern"], re.I) for tid, tool in selected.items()}
    found = {tid: {} for tid in selected}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Frozen article differs: " + paper["pmcid"])
        rows = list(paragraphs(ET.fromstring(raw)))
        for tid, pattern in patterns.items():
            key = (tid, paper["paper_id"])
            if tid not in NEW and key not in ROLES:
                continue
            anchors = []
            for row in rows:
                match = pattern.search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(), matched_text=match[0]))
            if not anchors:
                continue
            require(key in ROLES, "Additional named study requires review: " + str(key))
            primary, version, role, summary, scope = ROLES[key]
            require(any(a["paragraph_index"] == primary for a in anchors), "Missing primary paragraph: " + str(key))
            found[tid][paper["paper_id"]] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                named_paragraphs=anchors, primary_paragraph_index=primary, role=role, use_summary=summary,
                scope=scope, version_reported=version, review_disposition="direct")
    require({(tid, pid) for tid, records in found.items() for pid in records} == set(ROLES), "Role membership differs")
    return dict(checked_papers=len(papers), full_cohort_census=sorted(NEW),
                paper_specific_review={tid: ["P013"] for tid in selected if tid not in NEW}, roles=found)


def transition(cache):
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "LAVA predecessor differs")
    selected = {t["id"]: t for t in tools if (t["id"], "P013") in ROLES}
    require(len(selected) == 4, "Existing P013 selection differs")
    for tid, (name, pattern, role) in NEW.items():
        require(all(t["id"] != tid for t in registry + tools), "Duplicate package: " + tid)
        note = "The published use is source-reviewed. The cited package operation awaits qualification."
        definition = dict(id=tid, name=name, pattern=pattern, role=role, current_coverage="missing", existing_source=None, coverage_note=note)
        members = sorted(pid for tool_id, pid in ROLES if tool_id == tid)
        tool = dict(definition, papers=members, paper_count=len(members), implementation_status="missing",
                    implementation_source=None, implementation_scope=note, validation_note=note)
        registry.append(definition)
        tools.append(tool)
        selected[tid] = tool
    source = census(papers, cache, selected)
    groups = []
    for tid, tool in selected.items():
        records = source["roles"][tid]
        for paper in papers:
            pid = paper["paper_id"]
            if pid not in records:
                continue
            record = records[pid]
            anchor = next(a for a in record["named_paragraphs"] if a["paragraph_index"] == record["primary_paragraph_index"])
            if tid in NEW:
                paper["tools"].append(dict(tool_id=tid, tool=tool["name"], usage_context="analysis-method-description",
                    evidence_paragraph_sha256=anchor["paragraph_sha256"], evidence_source_kind="primary-jats",
                    evidence_locator=paper["fulltext_url"] + " (section: " + anchor["section"] + ")"))
            else:
                use = next(u for u in paper["tools"] if u["tool_id"] == tid)
                require(use["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Previous evidence anchor differs")
        groups.append((tool, review_uses(papers, ledger, tid, records, SOURCE)))
        for paper in papers:
            if tid in NEW and paper["paper_id"] in records:
                use = next(u for u in paper["tools"] if u["tool_id"] == tid)
                review = next(r for r in ledger["reviews"] if r["tool_id"] == tid and r["pmcid"] == paper["pmcid"])
                review.update(evidence_source_kind="primary-jats", evidence_locator=use["evidence_locator"], usage_context=use["usage_context"])
        tool["source_roles_reviewed"] = sum(r["tool_id"] == tid for r in ledger["reviews"])
        if "source_role_qualification" in tool:
            tool.setdefault("additional_source_role_qualifications", []).append(SOURCE)
        else:
            tool["source_role_qualification"] = SOURCE
    expected = totals()
    summary.update(current_effective_registry=REGISTRY, distinct_named_tools=len(tools),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers), reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=expected["pending_uses"], nucleosome_study_roles=SOURCE)
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated totals differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY, SOURCE], [papers, tools, summary, ledger, registry, source])}
    notice = ("Chromatin, peptide and mutation-spectrum methods",
              f"{expected['papers']} papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['observations']:,} observations · "
              f"{expected['reviewed_uses']:,} reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "The review adds Biostrings, seqPattern and BSgenome and resolves four existing tool uses in the nucleosome study.",
              "Use the genome package, reference build and study-specific operation recorded for each paper. Runtime qualification is separate.",
              GUIDE, NOTICE, "lava-local-correlation-notice")
    views = publish_review_views(before, META, papers, tools, summary, groups, None, notice, guide_label="Study methods and inputs")
    plan = views[META[6]].decode()
    # The common view renderer counts this batch. Keep the portfolio-wide paper count in the implementation plan.
    for tool, records in groups:
        if len(records) != tool["paper_count"]:
            counted = f'| {tool["name"]} | {len(records)} | {tool["implementation_status"]} |'
            require(plan.count(counted) == 1, "Implementation plan row differs: " + tool["name"])
            plan = plan.replace(counted, f'| {tool["name"]} | {tool["paper_count"]} | {tool["implementation_status"]} |')
    views[META[6]] = plan.encode()
    after.update(views)
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    old, new = transition(args.xml_cache)
    if args.apply:
        (ROOT / SOURCE).parent.mkdir(exist_ok=True, parents=True)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
