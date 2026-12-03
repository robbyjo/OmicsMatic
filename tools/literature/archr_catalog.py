"""Publish the three reviewed ArchR roles and reconcile the frozen catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import rtracklayer_catalog as prior
from majiq_catalog import read, encode
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "430ce7c0b33fcab7e0a6f6a2cade7c7ac85ca454"
DIR = "docs/literature/archr/"
QUAL, REGISTRY, SOURCE = [DIR + name + ".json" for name in ("QUALIFICATION", "REGISTRY", "SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/ArchrCli.java"
NOTE = "ArchR creates scored human hg38 Arrow files with tile and gene-score matrices. Java filters scored cell metadata with the study-specific QC cutoffs and original per-sample doublet quota."
ACTION = "Choose the reproductive paper or notebook thresholds explicitly. Inspect negative or missing doublet scores and use pre-doublet cells in their original order."
STUDIES = {
    "P153": ("1.0.2", "Benchmark of enhancer-gene link predictions across cell types",
             "The authors ran ArchR across all cell types within each dataset and used addPeak2GeneLinks to correlate log-normalized peak accessibility and gene expression across aggregated cells. The uniform benchmark allowed up to one megabase between a peak and transcription start site.",
             "The 1.0.2 peak-to-gene benchmark uses paired expression and chromatin data. Its prediction and benchmark statistics remain open."),
    "P008": ("unreported", "Per-library single-cell chromatin preprocessing",
             "The authors built tile and gene-score matrices, scored doublets and used ArchR for per-library QC, iterative LSI, clustering and embedding before annotation. The paper specifies at least 3,500 fragments and TSS enrichment 10. The notebook applies log10(nFrags) >= 3.25 and TSS enrichment >= 8 followed by the default doublet filter.",
             "Original Arrow creation, doublet scoring and both QC interpretations are supported. Public final metadata support comparison of TSS only. ArchR returned negative fallback scores on the reproductive panel, so its retained sets measure QC only. Integration, annotation, dimensionality reduction and embedding remain separate."),
    "P092": ("1.0.3", "Intestinal chromatin QC, clustering, regulatory peaks and cell-type analysis",
             "ArchR created 500 bp tile and gene-score matrices, scored doublets after filtering at 5,000 fragments and TSS enrichment 6, and supported iterative LSI, clustering, RNA label transfer, pseudobulk peak calling, marker peaks, motif enrichment, footprints, peak-promoter coactivity and insertion counts for downstream caQTL mapping.",
             "The fragment workflow runs the original study scoring settings and the script's filterRatio=2. The Supplementary Note describes a maximum of ten percent predicted doublets. Subsequent manual cluster removal, RNA integration, peak and motif analysis, and association mapping remain separate.")
}
AUTHOR_SOURCES = {
    "P153": ["https://github.com/anderssonlab/scE2G_analysis/tree/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction",
             "https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02695-8/MediaObjects/41588_2026_2695_MOESM1_ESM.pdf"],
    "P008": ["https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/preprocessing/scatacseq"],
    "P092": ["https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/tree/ec3570ab3f112b29905a7f744d640f1f3434c173/03single%20cell%20atac%20preprocess",
             "https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02755-z/MediaObjects/41588_2026_2755_MOESM1_ESM.pdf"]
}


def totals():
    return dict(prior.totals(), upstream=189, scoped_families=232, observations=2788, reviewed_uses=2414, pending_uses=374, missing_labels=217)


def census(papers, cache):
    roles = {}
    contextual = {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Article checksum mismatch")
        xml = ET.fromstring(raw)
        identifiers = [e.text.lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type") == "doi"]
        require(paper["doi"].lower() in identifiers, "Article DOI mismatch")
        anchors = []
        for row in paragraphs(xml):
            # Inline citation numbers can immediately follow the name in flattened JATS text.
            match = re.search(r"(?<![A-Za-z0-9_])ArchR(?![A-Za-z_])", row["text"],re.IGNORECASE)
            if match:
                anchors.append(dict(section=row["section"], paragraph_index=row["paragraph_index"],
                                    matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid = paper["paper_id"]
        if pid=="P039":
            require(len(anchors)==1 and anchors[0]["section"]=="Discussion","Unexpected Slide-tags role")
            contextual[pid]=dict(doi=paper["doi"],xml_sha256=paper["xml_sha256"],paragraphs=anchors,
                                 reason="The discussion lists ArchR as a compatible workflow. It does not report an ArchR analysis.")
            continue
        edition, role, use, scope = STUDIES[pid]
        cited = next((t for t in paper["tools"] if t["tool_id"] == "archr"), None)
        primary = next(a for a in anchors if a["paragraph_sha256"] == cited["evidence_paragraph_sha256"]) if cited else anchors[0]
        roles[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                          primary=primary, paragraphs=anchors, author_sources=AUTHOR_SOURCES[pid], edition=edition, role=role, use_summary=use, scope=scope)
    require(roles.keys() == STUDIES.keys(), "Unexpected ArchR population")
    return dict(checked_papers=len(papers), named_papers=len(roles)+len(contextual), papers=roles, contextual_mentions=contextual)


def transition(cache=None):
    q = read(ROOT / QUAL)
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0),"Native controls failed")
    require(q["deposited"]["intestinal"]["passing_both"]==178030 and
            sum(q["deposited"][k]["tss_below_10"] for k in ("early","females_late","males_late"))==7999,
            "Released cell metadata differ")
    require(set(q["comparisons"])=={"intestinal","reproductive-paper","reproductive-notebook"} and
            all(c["order_and_membership_equal"] and c["retained"]>0 for c in q["comparisons"].values()),
            "Independent original ArchR comparison incomplete")
    intestinal=q["released_cell_metrics"]["intestinal"]
    require(intestinal["fragments_exact"]==intestinal["tss_exact"]==intestinal["scored_cells"]==768,
            "Scored cell metrics disagree with released intestinal study data")
    require(q["edge_retained"]=={"1":1131,"2":1126} and
            q["controls"]==dict(missing_rscript=3,missing_r_packages=3,malformed_fragments=2,
                                duplicate_cell=2,all_four_withheld_results=True),"Failure or boundary checks differ")
    for name, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Source changed: "+name)
    refs = read(ROOT / DIR / "REFERENCE-GCS.json")
    require(len(refs)==9 and all(v["full_generation_readback"] and v["bytes"] and v["crc32c"] for v in refs.values()), "Reference readback incomplete")
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    roles = source["papers"]
    for paper in papers:
        r = roles.get(paper["paper_id"])
        if not r: continue
        use = next((t for t in paper["tools"] if t["tool_id"]=="archr"),None)
        if use is None:
            require(paper["paper_id"]=="P153","Unexpected missing observation")
            a=r["primary"]
            use=dict(tool_id="archr",tool="ArchR",extraction_score=None,version_reported_near_name=None,
                     evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],matched_text=a["matched_text"],
                     evidence_locator=paper["fulltext_url"]+" (section: "+a["section"]+")",
                     evidence_selection="individually-reviewed-complete-named-context-census",usage_context="analysis-method-description")
            paper["tools"].append(use)
        reviews = [t for t in ledger["reviews"] if (t["pmcid"],t["tool_id"])==(paper["pmcid"],"archr")]
        if not reviews:
            reviews = [dict(tool_id="archr",doi=paper["doi"],pmcid=paper["pmcid"])]
            ledger["reviews"].extend(reviews)
        for row in [use,*reviews]:
            row.update(analysis_role=r["role"], use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods and pinned author code"))
        use["review_status"] = "individually-reviewed-primary-source-roles; whole-paper-method-review-open"
    tool = next(t for t in inventory if t["id"]=="archr")
    provider = next(t for t in registry if t["id"]=="archr")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])=={"P008","P092"}, "Unexpected prior coverage")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,papers=sorted(roles),paper_count=len(roles),implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={p:r["scope"] for p,r in roles.items()},
                validation_note="Checked on deposited human fragment panels, original ArchR filterDoublets and released cell metadata.")
    counts = Counter(t["implementation_status"] for t in inventory)
    summary["paper_tool_observations"]=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,archr_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=189,scoped=232,including_existing_adapters=232+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(), "Updated counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice = ("ArchR single-cell chromatin QC and doublet filtering",
              "250 papers · 232 validated tool families (43 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 217 missing labels",
              NOTE,ACTION,"archr.md","archr-notice","rtracklayer-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,[(tool,roles)],None,notice))
    sums = checksums(before[SUMS])
    for name,content in after.items():
        if name.startswith(DATA+"/"): sums[Path(name).name]=hashlib.sha256(content).hexdigest()
    newline = "\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS] = "".join(v+"  "+k+newline for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    a=parser.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires all frozen full texts")
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
