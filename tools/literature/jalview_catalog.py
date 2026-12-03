"""Publish the three source-reviewed Jalview roles and reconcile the frozen catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import majiq_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "6687d9919f56df756d783346c8fdd1b4ddfa8aa1"
DIR = "docs/literature/jalview/"
QUAL, REGISTRY, SOURCE = [DIR + name + ".json" for name in ("QUALIFICATION", "REGISTRY", "SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/JalviewCli.java"
NOTE = "Native Java computes Jalview 2.11.3.2 protein conservation and centered window means. The original release renders protein or DNA alignments to SVG for inspection."
ACTION = "Use an aligned FASTA. Rendering requires the pinned 2.11.3.2 executable JAR. Supply original alignment inputs and a recorded column mask to reproduce manual curation."
STUDIES = {
    "P028": (None, "Visualization of the apoB100 multiple sequence alignment",
             "UniProt BLAST produced the apoB100 alignment. The authors used Jalview to display it.",
             "The headless visualizer was tested on an independent receptor alignment. The paper did not specify a Jalview edition, and its listed analysis repository did not supply the displayed alignment."),
    "P029": ("2.11.3.2", "Mge1 protein alignment visualization and conservation scoring",
             "The authors aligned yeast Mge1 orthologs with MAFFT, calculated conservation and viewed the alignment in Jalview 2.11.3.2. Figure 5a shows a five-residue window and Extended Data Fig. 7a shows column scores.",
             "All 19 checked columns in the ten-sequence figure excerpt matched the published bars and original scorer. Reproducing the full-length alignment and Figure 5a curve remains open."),
    "P235": ("9.0.5 (as printed; release unresolved)", "Manual assessment and trimming of mucin DNA alignments",
             "The authors inspected MAFFT alignments of intronic and intergenic mucin sequences in Jalview, removed segments they judged misaligned, and passed the curated sequences to IQ-TREE.",
             "The adapter renders a DNA alignment for inspection. The paper reports Jalview 9.0.5, an edition we could not match in the upstream archive. Its removal coordinates and exact curated alignments remain unresolved.")
}


def totals():
    return dict(prior.totals(), native=43, scoped_families=226, reviewed_uses=2401, pending_uses=385, missing_labels=222)


def census(papers, cache):
    roles = {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Article checksum mismatch")
        xml = ET.fromstring(raw)
        identifiers = [e.text.lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type") == "doi"]
        require(paper["doi"].lower() in identifiers, "Article DOI mismatch")
        anchors = []
        for row in paragraphs(xml):
            # Inline citation numbers can immediately follow the name in flattened JATS text.
            match = re.search(r"(?<![A-Za-z0-9_])Jalview(?![A-Za-z_])", row["text"], re.I)
            if match:
                anchors.append(dict(section=row["section"], paragraph_index=row["paragraph_index"],
                                    matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid = paper["paper_id"]
        edition, role, use, scope = STUDIES[pid]
        cited = next(t for t in paper["tools"] if t["tool_id"] == "jalview")
        primary = next(a for a in anchors if a["paragraph_sha256"] == cited["evidence_paragraph_sha256"])
        roles[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                          primary=primary, paragraphs=anchors, edition=edition, role=role, use_summary=use, scope=scope)
    require(roles.keys() == STUDIES.keys(), "Unexpected Jalview population")
    return dict(checked_papers=len(papers), named_papers=len(roles), papers=roles)


def transition(cache=None):
    q = prior.read(ROOT / QUAL)
    c = q["comparison"]
    require(c["study_bars"]["columns"] == 19 and c["study_bars"]["all_scores_equal"], "Published bars differ")
    require(set(c["conservation"]) == {"yeast-25","receptor-25","edge-0","edge-25","edge-100"}
            and all(r["original_symbols_equal"] and r["scores_and_centered_means_equal"] for r in c["conservation"].values()), "Original scoring differs")
    require(set(c["figures"]) == {"yeast","receptor","dna"} and all(r["original_bytes_equal"] for r in c["figures"].values()), "Original renderer differs")
    require(c["controls"] == {"even_window":2,"missing":3,"wrong":3} and q["java_tests"] == dict(tests=3,errors=0,failures=0,skipped=0), "Qualification controls differ")
    for name, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Source changed: "+name)
    refs = prior.read(ROOT / DIR / "REFERENCE-GCS.json")
    require(len(refs)==4 and all(v["full_generation_readback"] and v["bytes"] and v["crc32c"] for v in refs.values()), "Reference readback incomplete")
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog differs")
    source = census(papers,cache) if cache else prior.read(ROOT/SOURCE)
    roles = source["papers"]
    for paper in papers:
        r = roles.get(paper["paper_id"])
        if not r: continue
        use = next(t for t in paper["tools"] if t["tool_id"]=="jalview")
        reviews = [t for t in ledger["reviews"] if (t["pmcid"],t["tool_id"])==(paper["pmcid"],"jalview")]
        if not reviews:
            reviews = [dict(tool_id="jalview",doi=paper["doi"],pmcid=paper["pmcid"])]
            ledger["reviews"].extend(reviews)
        for row in [use,*reviews]:
            row.update(analysis_role=r["role"], use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
        use["review_status"] = "individually-reviewed-primary-source-roles; whole-paper-method-review-open"
    tool = next(t for t in inventory if t["id"]=="jalview")
    provider = next(t for t in registry if t["id"]=="jalview")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(), "Unexpected prior coverage")
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={p:r["scope"] for p,r in roles.items()},
                validation_note="Published yeast conservation bars, direct Jalview API comparisons and original protein and DNA SVG exports.")
    counts = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,jalview_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(native=43,scoped=226,including_existing_adapters=226+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(), "Updated counts differ")
    after = {n:prior.encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice = ("Jalview alignment conservation and visualization",
              "250 papers · 226 validated tool families (43 native, 183 upstream) · 2,401 reviewed uses · 385 pending uses · 222 missing labels",
              NOTE,ACTION,"jalview.md","jalview-notice","majiq-notice")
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
