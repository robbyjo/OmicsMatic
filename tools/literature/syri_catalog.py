"""Publish the three source-reviewed SyRI roles and reconcile the frozen catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import jalview_catalog as prior
from majiq_catalog import read, encode
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "32c636ae13019ae322053dc77451041dae21c5a1"
DIR = "docs/literature/syri/"
QUAL, REGISTRY, SOURCE = [DIR + name + ".json" for name in ("QUALIFICATION", "REGISTRY", "SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/SyriCli.java"
NOTE = "SyRI 1.6.3 calls rearrangements and local variation from aligned assemblies. The Java inversion filter converts reference coordinates to BED, calculates union coverage by L1 models and applies recorded review decisions."
ACTION = "Supply matching chromosome assemblies or EQX alignments. For inversion filtering, check the reference assembly, repeat-model annotation and manual review decisions before comparing study counts."
STUDIES = {
    "P066": (None, "Host autosomal structural variation between assemblies",
             "The authors aligned oriented, repeat-masked autosomes with minimap2, called structural variation with SyRI and visualized the calls with plotsr.",
             "The assembly and BAM operations were tested on mouse and grape chromosomes. The authors did not report a SyRI version. The bat autosome masks and reported genome-wide counts were not reproduced."),
    "P109": ("1.6.3", "Synteny and structural rearrangements among grape haplotypes",
             "The authors compared assemblies from 27 grape haplotypes and an outgroup using SyRI 1.6.3 and visualized the resulting alignments in plotsr 1.0.0.",
             "Two deposited WGT2T haplotypes were compared on the complete chromosome 19 with the reported SyRI release. The alignment settings used for this qualification are explicit. The complete multi-accession comparison and plotsr graphics remain open."),
    "P164": ("1.6.3", "Inversion calling and curation in T2T mouse genomes",
             "The authors aligned C57BL/6J and CAST/EiJ assemblies with minimap2 2.21, sorted and indexed BAMs using samtools 1.10 and called inversions with SyRI 1.6.3. They screened repetitive calls, reviewed dotplots and excluded inversions covered at least 95% by L1 models.",
             "The release-matched workflow was compared on chromosome 19, including the native L1-coverage calculation. The text reports 131 inversions and cites Table 12. The deposited ST19 has 133 distinct CAST-versus-C57 intervals. Genome-wide calls, the authors’ exact masks and manual review remain open.")
}


def totals():
    return dict(prior.totals(), upstream=184, scoped_families=227, reviewed_uses=2404, pending_uses=382, missing_labels=221)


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
            match = re.search(r"(?<![A-Za-z0-9_])SyRI(?![A-Za-z_])", row["text"])
            if match:
                anchors.append(dict(section=row["section"], paragraph_index=row["paragraph_index"],
                                    matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid = paper["paper_id"]
        edition, role, use, scope = STUDIES[pid]
        cited = next(t for t in paper["tools"] if t["tool_id"] == "syri")
        primary = next(a for a in anchors if a["paragraph_sha256"] == cited["evidence_paragraph_sha256"])
        roles[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                          primary=primary, paragraphs=anchors, edition=edition, role=role, use_summary=use, scope=scope)
    require(roles.keys() == STUDIES.keys(), "Unexpected SyRI population")
    return dict(checked_papers=len(papers), named_papers=len(roles), papers=roles)


def transition(cache=None):
    q = read(ROOT / QUAL)
    c = q["comparison"]
    require(set(c["original"]) == {"grape","mouse","grape-sam"} and all(v["table_equal"] and v["vcf_records_equal"] and v["summary_equal"] for v in c["original"].values()), "Original calls differ")
    require(c["mouse_filter"]["bedtools_exact"] and c["mouse_table"]["deposited_genomewide_rows"]==133 and c["mouse_table"]["deposited_chr19_rows"]==4, "Mouse comparison changed")
    require(c["original"]["grape"]["rows"]==92543 and c["original"]["mouse"]["rows"]==544693
            and c["mouse_filter"]["raw_inversions"]==13 and c["mouse_filter"]["decisions"]["keep"]==6, "Chromosome coverage changed")
    truth=c["synthetic_multichromosome"]
    require(set(truth["exact_block_input_events"])=={"INV","TRANS"} and truth["mapper_input_events"]=={"INV":0,"TRANS":0}
            and truth["direct_table_equal"], "Known-event sensitivity comparison changed")
    require(c["controls"]=={"missing":3,"invalid_alignment":2} and q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0), "Qualification controls differ")
    for name, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Source changed: "+name)
    refs = read(ROOT / DIR / "REFERENCE-GCS.json")
    require(len(refs)==12 and all(v["full_generation_readback"] and v["bytes"] and v["crc32c"] for v in refs.values()), "Reference readback incomplete")
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    roles = source["papers"]
    for paper in papers:
        r = roles.get(paper["paper_id"])
        if not r: continue
        use = next(t for t in paper["tools"] if t["tool_id"]=="syri")
        reviews = [t for t in ledger["reviews"] if (t["pmcid"],t["tool_id"])==(paper["pmcid"],"syri")]
        if not reviews:
            reviews = [dict(tool_id="syri",doi=paper["doi"],pmcid=paper["pmcid"])]
            ledger["reviews"].extend(reviews)
        for row in [use,*reviews]:
            row.update(analysis_role=r["role"], use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
        use["review_status"] = "individually-reviewed-primary-source-roles; whole-paper-method-review-open"
    tool = next(t for t in inventory if t["id"]=="syri")
    provider = next(t for t in registry if t["id"]=="syri")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(), "Unexpected prior coverage")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={p:r["scope"] for p,r in roles.items()},
                validation_note="Release-matched whole-chromosome mouse and grape calls, native BED coverage compared with bedtools, and published ST19 coordinates.")
    counts = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,syri_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=184,scoped=227,including_existing_adapters=227+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(), "Updated counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice = ("SyRI assembly comparison and inversion filtering",
              "250 papers · 227 validated tool families (43 native, 184 upstream) · 2,404 reviewed uses · 382 pending uses · 221 missing labels",
              NOTE,ACTION,"syri.md","syri-notice","jalview-notice")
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
