"""Publish the three source-reviewed InterProScan roles and reconcile the frozen catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import verkko_catalog as prior
from majiq_catalog import read, encode
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "191db3c337a66bb0915475337f18dc875f8b9a3a"
DIR = "docs/literature/interproscan/"
QUAL, REGISTRY, SOURCE = [DIR + name + ".json" for name in ("QUALIFICATION", "REGISTRY", "SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/InterproscanCli.java"
NOTE = "InterProScan 5 annotates crop proteins against member signature databases. Native Java summarizes protein domains, Pfam occurrences and Gene Ontology terms, including the wheat repository's separate score-string selection."
ACTION = "Use the matching release and complete signature data. Supply the original protein FASTA to count proteins without matches. Check the run log and named applications before comparing annotation coverage or interpreting missing hits."
STUDIES = {
    "P101": ("5.52-86.0", "Protein-coding gene annotation and GO/Pfam annotation of population DEGs",
             "The authors used InterProScan 5.52-86.0 for functional annotation of protein-coding genes and for GO and Pfam annotations of population differentially expressed genes. KEGG assignments and enrichment testing used separate tools.",
             "Validation uses translated coding sequences from deposited BC264 models. The full accession panels, differential-expression selection, KEGG and enrichment steps remain separate."),
    "P171": ("5.73", "High-confidence wheat gene annotation and domain prediction",
             "The authors used InterProScan 5.73 to annotate high-confidence proteins with GO, InterPro and pathway options, disabling precomputed matches. They also used domain predictions in classifying NLR genes. The public workflow includes an example match table and a score-string rule for selecting GO terms.",
             "The 5.73-104.0 distribution corresponds to the named software series. The native import is checked against the complete released example table and both original selection functions. The example's 2023 date does not establish that it came from the study's wheat scans. All-accession annotation and gene family classification remain open."),
    "P248": ("5.59_91.0", "Domain annotation of cucumber gene models",
             "The authors initially identified nucleotide-binding resistance genes among EVidenceModeler annotations using InterProScan 5.59_91.0. Their subsequent genomic search and gene-model annotation used NLR-Annotator and BRAKER2.",
             "The matching distribution is 5.59-91.0. The public 9930 reference protein panel is an independent input. The complete EVidenceModeler inputs, study-specific domain selection and reannotation remain open.")
}


def totals():
    return dict(prior.totals(), upstream=186, scoped_families=229, reviewed_uses=2409, pending_uses=377, missing_labels=219)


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
            match = re.search(r"(?<![A-Za-z0-9_])InterProScan(?![A-Za-z_])", row["text"],re.IGNORECASE)
            if match:
                anchors.append(dict(section=row["section"], paragraph_index=row["paragraph_index"],
                                    matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid = paper["paper_id"]
        edition, role, use, scope = STUDIES[pid]
        cited = next(t for t in paper["tools"] if t["tool_id"] == "interproscan")
        primary = next(a for a in anchors if a["paragraph_sha256"] == cited["evidence_paragraph_sha256"])
        roles[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                          primary=primary, paragraphs=anchors, edition=edition, role=role, use_summary=use, scope=scope)
    require(roles.keys() == STUDIES.keys(), "Unexpected InterProScan population")
    return dict(checked_papers=len(papers), named_papers=len(roles), papers=roles)


def transition(cache=None):
    q = read(ROOT / QUAL)
    native=q["example"]
    require(native["match_records"]==2819 and native["proteins"]==241 and native["pfam_rows"]==375
            and native["go_pairs"]==486 and native["author_rows"]==180 and native["author_bytes_equal"]
            and native["proteins_with_different_term_set"]==97, "Published example comparison changed")
    runs=q["runs"]
    require(set(runs)=={"millet-pfam","millet-all","wheat-all","cucumber-all"}, "Missing historical release or requested role")
    for name,r in runs.items():
        require(r["all_original_records_equal_except_date_and_order"] and r["all_protein_fields_equal"]
                and r["all_go_pairs_and_sources_equal"] and r["all_pfam_rows_equal"]
                and r["proteins"]==12 and r["match_records"]>0, "Scan comparison failed: "+name)
    control=q["duplicate_and_no_hit_control"]
    require(control["proteins"] == 3 and control["proteins_with_hits"] == 2
            and control["match_records"] == control["pfam_rows"] == 2
            and control["all_original_records_equal_except_date_and_order"] and control["all_protein_fields_equal"],
            "Duplicate identifiers or no-hit denominator changed")
    require(q["controls"] == {"invalid":2, "missing":3, "wrong_release":3}, "Failure or skip status changed")
    require(q["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0), "Unexpected targeted test status")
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
        use = next(t for t in paper["tools"] if t["tool_id"]=="interproscan")
        reviews = [t for t in ledger["reviews"] if (t["pmcid"],t["tool_id"])==(paper["pmcid"],"interproscan")]
        if not reviews:
            reviews = [dict(tool_id="interproscan",doi=paper["doi"],pmcid=paper["pmcid"])]
            ledger["reviews"].extend(reviews)
        for row in [use,*reviews]:
            row.update(analysis_role=r["role"], use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
        use["review_status"] = "individually-reviewed-primary-source-roles; whole-paper-method-review-open"
    tool = next(t for t in inventory if t["id"]=="interproscan")
    provider = next(t for t in registry if t["id"]=="interproscan")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(), "Unexpected prior coverage")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={p:r["scope"] for p,r in roles.items()},
                validation_note="Direct original scan comparisons on three crop protein panels and exact comparison with the published GO-selection example.")
    counts = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,interproscan_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=186,scoped=229,including_existing_adapters=229+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(), "Updated counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice = ("InterProScan protein annotation and GO summaries",
              "250 papers · 229 validated tool families (43 native, 186 upstream) · 2,409 reviewed uses · 377 pending uses · 219 missing labels",
              NOTE,ACTION,"interproscan.md","interproscan-notice","verkko-notice")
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
