"""Verify the complete Cutadapt name census, preserving prior reviews and the wrapper-only citation."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from collect_omics_review import words
from illumina_study_catalog import META, paragraphs, review_uses, verify_roles

BASE = "9a34ccff95def94dfcc38d1407f56d9fd9f7f799"
OUTPUT = "docs/literature/cutadapt-study-roles/SOURCE-ROLES.json"
PRIOR = {"P001", "P061", "P122", "P163"}
# Tuples preserve the source-specific operation, versions and the boundary of the observation.
NEW = {
    "P003": ("Adapter trimming for human CUT&RUN chromatin profiles", None,
             "Removed adapters from CUT&RUN reads before local Bowtie 2 alignment. The H1 cell CUT&RUN marks were processed this way for the replication initiation-zone analysis.",
             "The two passages describe the same processing sequence. SAMtools performed downstream filtering and deepTools computed coverage. Adapter identities and Cutadapt settings are unreported."),
    "P004": ("Paired-end adapter trimming of reanalyzed mouse chromatin datasets", "3.4",
             "Used Cutadapt 3.4 on both mates of public chromatin sequencing reads, supplying CTGTCTCTTATA and AGATCGGAAGAGC as alternate adapters on each mate and requiring a 20-base minimum length. Trimmed reads were aligned to GRCm38 with Bowtie 2.",
             "The recipe repeats -a and -A. A workflow accepting only one adapter per mate cannot represent the full reported adapter set."),
    "P013": ("Adapter and quality trimming of H1 ChIP–seq and input reads", None,
             "Trimmed embryonic stem-cell H1 ChIP–seq reads and their matched inputs using a specified 3′ adapter and Phred cutoff 30 before mouse-genome alignment.",
             "The Methods give the -a adapter and -q 30 arguments. The nearby citation number 66 is a bibliography reference. The Cutadapt version is unreported."),
    "P016": ("RNA-seq, ATAC-seq and Dip-C read preprocessing", "1.17 (Dip-C only)",
             "Removed adapters before STAR alignment of mouse RNA-seq and before Bowtie 2 alignment of ATAC-seq. Cutadapt 1.17 separately trimmed Dip-C reads before BWA alignment and single-cell contact processing.",
             "Only the Dip-C paragraph gives a Cutadapt version. The ATAC insert-size and RNA mapping-quality settings belong to downstream tools."),
    "P032": ("FASTQ trimming for bulk RNA-seq and CUT&RUN", "2.10 (bulk RNA-seq) and 1.18 (CUT&RUN)",
             "Cutadapt 2.10 trimmed adapters from bulk RNA-seq FASTQs before separate seqtk quality trimming and STAR alignment. Cutadapt 1.18 trimmed CUT&RUN FASTQs before Bowtie 2 alignment.",
             "Each assay has its own reported version. The CUT&RUN mapping switches and bulk RNA quality trimming are attributed to their respective downstream programs."),
    "P051": ("Adapter and quality filtering of bulk neutrophil RNA-seq", "4.9",
             "Processed mouse and human-derived neutrophil RNA-seq reads with Cutadapt 4.9. The authors report Illumina adapter removal, a mismatch allowance of one per ten bases, five-base overlap and 30-base minimum read length before FastQC and RSEM.",
             "The authors also report removing low-quality reads. The passage supplies no numerical base-quality cutoff or adapter sequence."),
    "P053": ("Single-cell FASTQ demultiplexing in a methylome/contact pipeline", "2.10",
             "The cemba-data preprocessing workflow used Cutadapt 2.10 to demultiplex FASTQ reads into individual cells before read QC, mapping, methylome profiles and chromatin contact calling.",
             "The reported output is cell-resolved FASTQ data. Reproducing this step requires the study barcode scheme and output routing. A generic trimming command does not establish equivalent demultiplexing."),
    "P054": ("Read orientation and primer trimming of environmental community rRNA data", "3.4",
             "After PacBio barcode processing with Lima, Cutadapt 3.4 oriented community rRNA operon reads, removed primers and filtered by length. The authors also used it in scripts that trimmed bacterial and eukaryotic marker-gene fragments before community profiling.",
             "The report distinguishes Cutadapt's sequence matching from fallback trimming against the SILVA alignment with SINA. Diversity estimation and downstream clustering use separate software."),
    "P091": ("Assignment of merged reads to target-specific files", None,
             "When human FGFR targets shared an index, the authors used Cutadapt to split the merged reads according to custom target adapters. Matched sequences were kept intact and each adapter group was written to a separate file before mapping.",
             "Forward-read trimming and mate merging were assigned to Trimmomatic and FLASH. This demultiplexing use requires sequence-preserving routing. The Cutadapt version and complete command are unreported."),
    "P113": ("Adapter trimming for RNA-seq reanalysis", None,
             "Trimmed adapters from downloaded RNA-seq reads in the CTCF/cohesin study before STAR mapping and subsequent exclusion of tRNA and rRNA mappings.",
             "The authors give the Cutadapt methods DOI. The version and adapter or quality parameters are unreported."),
    "P133": ("Single-end RNA-seq and paired-end ATAC-seq adapter trimming", "2.6",
             "Trimmed single-end RNA-seq FASTQs and removed Illumina Nextera adapters from paired-end ATAC-seq FASTQs with Cutadapt 2.6, using -q 10 and -m 20 in both assays. FastQC assessed the trimmed reads before assay-specific alignment.",
             "The ATAC paragraph places superscript reference 86 immediately after the literal version 2.6 in JATS. The fused plain-text string 2.686 is not an executable release."),
    "P148": ("Paired-read adapter, primer and quality preprocessing", "1.9.1",
             "Cutadapt 1.9.1 removed adapter and primer sequence from paired metagenomic reads and trimmed low-quality 3′ ends. The authors discarded trimmed reads shorter than 50 bases before taxonomic profiling.",
             "The two read orientations had separate overlap settings and a reported quality threshold of 17. This observation covers read preprocessing. Control-read removal and taxonomic attribution were separate steps."),
    "P172": ("FASTQ trimming before alignment for human mRNA sequencing", "1.16",
             "Trimmed paired-end mRNA-seq FASTQs with Cutadapt 1.16. FastQC evaluated the reads, and reads passing QC were aligned to GRCh38 with STAR before exon counting.",
             "The authors specify the Cutadapt release but give no adapter sequence, trimming threshold or complete command."),
    "P174": ("Trimming of human peripheral-blood methylome FASTQs", None,
             "Following FastQC, Cutadapt trimmed raw reads from enzymatic methyl-seq capture libraries. BWA-meth aligned the resulting reads to GRCh38 before duplicate marking and methylation calling.",
             "The cited Cutadapt method is used directly. Its release and trimming parameters are unreported."),
    "P183": ("Quality and adapter trimming across human brain RNA-seq cohorts", None,
             "After FastQC, Cutadapt removed low-quality bases and adapters in ten primary brain RNA-seq datasets. The processed reads were mapped to hg19 with two-pass STAR and assembled with StringTie for long noncoding RNA identification.",
             "The alignment and transcript-assembly settings are separate from Cutadapt. The authors give no Cutadapt release, adapter sequences or thresholds."),
}


def frozen(path):
    return json.loads(subprocess.check_output(["git", "show", BASE + ":" + path], cwd=ROOT))


def digest(value):
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def binding(row):
    return dict(paragraph_index=row["paragraph_index"], section=row["section"], paragraph_sha256=digest(row["text"]))


def check(cache):
    papers, inventory, ledger = [frozen(META[i]) for i in (0, 1, 7)]
    tool = next(t for t in inventory if t["id"] == "cutadapt")
    pattern = re.compile(tool["pattern"], re.I)
    old_pmcids = {r["pmcid"] for r in ledger["reviews"] if r["tool_id"] == "cutadapt"}
    assert {p["paper_id"] for p in papers if p["pmcid"] in old_pmcids} == PRIOR
    records, bibliography, exclusions = {}, {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Unexpected article: " + pid)
        root = ET.fromstring(raw)
        parents = {child: node for node in root.iter() for child in node}
        rows = list(paragraphs(root))
        selected = [r for r in rows if pattern.search(r["match_text"])]
        named = [dict(**binding(row), matched_text=pattern.search(row["match_text"])[0]) for row in selected]
        # Check complete JATS paragraph/caption/table content in addition to the canonical Methods extraction.
        for node in root.iter():
            if node.tag not in ("p", "title", "td", "list-item", "caption") or not pattern.search(words(node)):
                continue
            ancestor = node
            while ancestor in parents and ancestor.tag != "ref":
                ancestor = parents[ancestor]
            if ancestor.tag != "ref" and words(node) not in {r["text"] for r in selected}:
                raise ValueError("Unreviewed named passage outside the indexed paper paragraphs: " + pid)
        refs = [r for r in root.findall(".//ref") if pattern.search(words(r))]
        if refs:
            bibliography[pid] = [dict(xml_id=r.get("id"), reference_sha256=digest(words(r))) for r in refs]
        if not named:
            if refs:
                assert pid == "P099" and refs[0].get("id") == "CR85"
                linked = []
                for xref in root.findall(".//xref[@rid='CR85']"):
                    node = xref
                    while node in parents and node.tag != "p":
                        node = parents[node]
                    linked.extend(binding(r) for r in rows if r["text"] == words(node))
                assert len(linked) == 1
                exclusions[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                                       citation=bibliography[pid][0], cited_from=linked,
                                       disposition="wrapper reference; no additional standalone observation",
                                       reason="The EasySci Methods report running Trim Galore with defaults. Only the title of its cited wrapper release names Cutadapt and FastQC.")
            continue
        use = next(u for u in paper["tools"] if u["tool_id"] == "cutadapt")
        primary = next(a for a in named if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        if pid in NEW:
            role, version, usage, scope = NEW[pid]
            disposition = "new_semantic_review"
        else:
            assert pid in PRIOR
            role, version, usage, scope = [use[k] for k in ("analysis_role", "version_reported_near_name", "use_summary", "implementation_scope_note")]
            disposition = "prior_review_preserved"
        records[pid] = dict(role=role, version_reported=version, use_summary=usage, scope=scope,
                            review_disposition=disposition, primary_paragraph_index=primary["paragraph_index"],
                            named_paragraphs=named, **{k: paper[k] for k in ("doi", "pmcid", "xml_sha256")})
    assert records.keys() == NEW.keys() | PRIOR and exclusions.keys() == {"P099"}
    source = dict(checked_papers=len(papers), baseline=BASE, pending_review_ids=list(NEW),
                  prior_review_ids=sorted(PRIOR), roles=dict(cutadapt=records), bibliography_name_census=bibliography,
                  wrapper_only_exclusions=exclusions, new_tool_family_credit=0)
    verify_roles(papers, cache, source, {"cutadapt": pattern})
    prior_bytes = [json.dumps(r, sort_keys=True) for r in ledger["reviews"]]
    pending_roles = {k: records[k] for k in NEW}
    rendered = review_uses(papers, ledger, "cutadapt", pending_roles, OUTPUT)
    assert set(rendered) == NEW.keys() and len(ledger["reviews"]) == len(prior_bytes) + len(NEW)
    assert [json.dumps(r, sort_keys=True) for r in ledger["reviews"][:len(prior_bytes)]] == prior_bytes
    return source


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    doc = check(args.xml_cache)
    if args.write:
        (ROOT / OUTPUT).parent.mkdir(parents=True, exist_ok=True)
        (ROOT / OUTPUT).write_bytes((json.dumps(doc, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    elif json.loads((ROOT / OUTPUT).read_bytes()) != doc:
        raise ValueError("Published Cutadapt source roles differ")
    print(f"Verified {len(doc['roles']['cutadapt'])} observations ({len(NEW)} new reviews), {len(PRIOR)} preserved reviews and one wrapper-only citation.")
