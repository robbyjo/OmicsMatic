"""Publish the three source-reviewed Verkko roles and reconcile the frozen catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import syri_catalog as prior
from majiq_catalog import read, encode
from ascat_catalog import checksums
from catalog_count_invariants import validate
from collect_omics_review import paragraphs
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "46b4880d1b672e510e975d80a03a8575360d5365"
DIR = "docs/literature/verkko/"
QUAL, REGISTRY, SOURCE = [DIR + name + ".json" for name in ("QUALIFICATION", "REGISTRY", "SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/VerkkoCli.java"
NOTE = "Verkko 1.3.1 and 2.0 hybrid assembly uses HiFi and nanopore reads. The native Java command summarizes scaffolds and gap-split contigs from plain or compressed FASTA."
ACTION = "Select the study release and supply distinct HiFi and nanopore libraries. For trio phasing, provide both parental homopolymer-compressed k-mer databases. Inspect assembly coverage, identity and haplotype assignments before biological interpretation."
STUDIES = {
    "P164": ("1.3.1", "Hybrid assembly of two mouse subspecies with parental k-mer phasing",
             "The authors assembled HiFi and nanopore reads in Verkko 1.3.1 with parental haplotype-specific k-mers prepared using Merqury in homopolymer-compressed space. They compared read subsets and assembly quality before selecting base assemblies for subsequent curation.",
             "The release-matched hybrid workflow and parental k-mer mode were tested separately on public reads and a chromosome 19 diploid control. Native FASTA statistics were compared with the deposited final mouse assemblies. The original read subsets, full genome assembly, curation and polishing remain outside this comparison."),
    "P171": ("2.0", "Hybrid read assembly for the tetraploid wheat pangenome",
             "The authors used Verkko 2.0 and hifiasm for hybrid assembly with HiFi and ultra-long nanopore reads longer than 100 kb and above QV 10. Their chromosome-by-chromosome strategy applied to NextDenovo.",
             "The 2.0 hybrid read workflow was exercised on the upstream public read set. The wheat read selection, polyploid assembly integration, chromosome scaffolding and pangenome statistics remain open."),
    "P235": ("2.0", "Reuse of six primate assemblies generated with Verkko",
             "The mucin study used six previously generated Primate T2T assemblies built with Verkko 2.0 from HiFi and ultra-long nanopore reads. These assemblies supplied sequence for comparison of the mucin region.",
             "This is reuse of externally generated assemblies. The 2.0 hybrid operation was tested independently. The project has not reconstructed those primate assemblies or the mucin-locus analyses.")
}


def totals():
    return dict(prior.totals(), upstream=185, scoped_families=228, reviewed_uses=2406, pending_uses=380, missing_labels=220)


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
            match = re.search(r"(?<![A-Za-z0-9_])Verkko(?![A-Za-z_])", row["text"],re.IGNORECASE)
            if match:
                anchors.append(dict(section=row["section"], paragraph_index=row["paragraph_index"],
                                    matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if not anchors:
            continue
        pid = paper["paper_id"]
        edition, role, use, scope = STUDIES[pid]
        cited = next(t for t in paper["tools"] if t["tool_id"] == "verkko")
        primary = next(a for a in anchors if a["paragraph_sha256"] == cited["evidence_paragraph_sha256"])
        roles[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                          primary=primary, paragraphs=anchors, edition=edition, role=role, use_summary=use, scope=scope)
    require(roles.keys() == STUDIES.keys(), "Unexpected Verkko population")
    return dict(checked_papers=len(papers), named_papers=len(roles), papers=roles)


def transition(cache=None):
    q = read(ROOT / QUAL)
    c = q["comparison"]
    require(set(c["assemblies"])=={"k12-131","k12-20","mouse-trio"}, "Missing release or trio comparison")
    for bundles in c["assemblies"].values():
        for result in bundles.values():
            require(result["byte_equal"] and result["direct_sha256"]==result["packaged_sha256"]
                    and result["direct_mapping"]==result["packaged_mapping"], "Direct and packaged consensus differ")
            for mode in ("direct_mapping","packaged_mapping"):
                require(any(v["reference_covered_bp"]/v["reference_bp"]>=0.90 and v["alignment_identity"]>=0.98
                            for v in result[mode].values()), "Reference comparison failed")
    require(set(c["assemblies"]["mouse-trio"])=={"assembly","assembly.haplotype1","assembly.haplotype2"},
            "Missing parental outputs")
    for suffix,parent in [("1","C57"),("2","CAST")]:
        mapping=c["assemblies"]["mouse-trio"]["assembly.haplotype"+suffix]["packaged_mapping"]
        require(set(mapping)=={parent} and mapping[parent]["alignment_identity"]==1
                and mapping[parent]["reference_covered_bp"]/mapping[parent]["reference_bp"]>0.99,
                "Unexpected parental assignment")
    require(c["disconnected_trio"]["packaged_exit"]==2 and not c["disconnected_trio"]["published_results"],
            "Missing original disconnected-graph failure")
    require(set(c["full_mouse_assemblies"])=={"C57","CAST"} and all(len(m["native_ncbi_pairs"])==9 and not m["differences"]
            for m in c["full_mouse_assemblies"].values()), "NCBI assembly comparison failed")
    require(c["controls"]==dict(missing_runtime=3,wrong_version=3,resume_equal=0,resume_changed=2,active_work=2)
            and q["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0), "Qualification controls failed")
    for name, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Source changed: "+name)
    refs = read(ROOT / DIR / "REFERENCE-GCS.json")
    require(len(refs)==7 and all(v["full_generation_readback"] and v["bytes"] and v["crc32c"] for v in refs.values()), "Reference readback incomplete")
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    roles = source["papers"]
    for paper in papers:
        r = roles.get(paper["paper_id"])
        if not r: continue
        use = next(t for t in paper["tools"] if t["tool_id"]=="verkko")
        reviews = [t for t in ledger["reviews"] if (t["pmcid"],t["tool_id"])==(paper["pmcid"],"verkko")]
        if not reviews:
            reviews = [dict(tool_id="verkko",doi=paper["doi"],pmcid=paper["pmcid"])]
            ledger["reviews"].extend(reviews)
        for row in [use,*reviews]:
            row.update(analysis_role=r["role"], use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       evidence_paragraph_sha256=r["primary"]["paragraph_sha256"],
                       supporting_evidence=[a for a in r["paragraphs"] if a!=r["primary"]],
                       source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
        use["review_status"] = "individually-reviewed-primary-source-roles; whole-paper-method-review-open"
    tool = next(t for t in inventory if t["id"]=="verkko")
    provider = next(t for t in registry if t["id"]=="verkko")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(), "Unexpected prior coverage")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,paper_role_coverage={p:r["scope"] for p,r in roles.items()},
                validation_note="Public hybrid assembly control for both editions, separate diploid mouse phasing control, and native contiguity statistics on both complete deposited mouse assemblies.")
    counts = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,verkko_qualification=QUAL,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(upstream=185,scoped=228,including_existing_adapters=228+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(), "Updated counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,inventory,summary,ledger,registry,source])}
    notice = ("Verkko hybrid assembly and FASTA statistics",
              "250 papers · 228 validated tool families (43 native, 185 upstream) · 2,406 reviewed uses · 380 pending uses · 220 missing labels",
              NOTE,ACTION,"verkko.md","verkko-notice","syri-notice")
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
