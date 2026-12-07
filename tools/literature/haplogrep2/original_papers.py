"""Compare human 1000 Genomes results against two original published data products."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def tsv(path):
    with path.open() as stream: return list(csv.DictReader(stream, delimiter="\t"))


def paper_table(pdf, pdftotext):
    assert hashlib.sha256(pdf.read_bytes()).hexdigest() == "0d254c28fd734e22ce4e7701659c96974564be4d6a6ba732766fb421a67d44a3"
    s = subprocess.check_output([pdftotext,"-layout",str(pdf),"-"],text=True)
    # The heading occurs in both the table of contents and the actual table.
    table = s.rsplit("Suppl.Table 3: Data from the 1000G Phase 1 (2) of 1,074 samples.",1)[1].split("Suppl.Table 4:")[0]
    data = {}
    for line in table.splitlines():
        if not re.match(r"^(NA|HG)\d{5}\s", line): continue
        key, kul, ham, jac, kim = re.split(r"\s{2,}",line.strip())
        group, quality = re.fullmatch(r"(.*) \(([0-9.]+)\)",kul).groups()
        data[key] = (dict(kulczynski={group},hamming=set(ham.split(", ")),jaccard=set(jac.split(", ")),
                          kimura2p=set(kim.split(", "))), float(quality))
    assert len(data) == 20
    return data


def metric_comparison(metrics, expected, build):
    names = ("kulczynski","hamming","jaccard","kimura2p")
    calls = {m:{r["sample"]:r for r in tsv(metrics / (build+"-"+m+".tsv"))} for m in names}
    ids = set(calls["kulczynski"])
    assert len(ids)==1074 and all(set(calls[m])==ids for m in names) and set(expected)<=ids
    checked = {m:Counter() for m in names}
    all_first = all_sets = shared_top = censored = matched_scores = 0
    differences, no_shared_best, present = set(), set(), set()
    deviations = []
    for sample in ids:
        rows = [calls[m][sample] for m in names]
        top = [r["first"] for r in rows]
        top_sets = [set(r["tied_candidates"].split("|")) for r in rows]
        censored += sum(r["censored_at_rank_limit"]=="true" for r in rows)
        first_equal = len(set(top))==1
        all_first += first_equal
        all_sets += all(t==top_sets[0] for t in top_sets)
        shared_top += bool(set.intersection(*top_sets))
        if not set.intersection(*top_sets): no_shared_best.add(sample)
        if not first_equal: differences.add(sample)
        if sample not in expected: continue
        present.add(sample)
        groups, target_quality = expected[sample]
        for m, first, observed_set in zip(names, top, top_sets):
            original_set=groups[m]
            checked[m]["first_is_published_candidate"] += first in original_set
            checked[m]["all_tied_candidates_exact"] += observed_set==original_set
        error = abs(float(rows[0]["value"])-target_quality)
        deviations.append(error)
        matched_scores += error <= 0.00050000001
    assert present == set(expected)
    return dict(samples=len(ids), first_label_agreement_four=all_first,
        identical_all_four_best_label_sets=all_sets, overlap_of_all_four_best_label_sets=shared_top,
        published_table1_percent=98.0, observed_first_label_percent=100*all_first/len(ids),
        published_table3_named_discordant=len(expected),
        of_named_paper_samples_first_label_discordant=len(present & differences),
        first_label_discordant_outside_named_paper_samples=len(differences-present),
        of_named_paper_samples_no_shared_best=len(present & no_shared_best),
        no_shared_best_outside_named_paper_samples=len(no_shared_best-present),
        paper_metric_comparisons=checked, paper_qualities_within_printed_rounding=matched_scores,
        paper_quality_maximum_absolute_error=max(deviations), capped_metric_results=censored)


def published_labels(workbook):
    assert hashlib.sha256(workbook.read_bytes()).hexdigest() == "3d445ddc4d6b5f06f84fb1150ef9ba1d1019c6d9b8f6da4fd4b60d5fbf13c349"
    m = {"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(workbook) as z:
        shared = ["".join(r.itertext()) for r in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result = {}
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//m:row",m):
            fields = {}
            for cell in row.findall("m:c",m):
                v = cell.find("m:v",m)
                if v is None: continue
                fields[re.sub(r"\d", "", cell.attrib["r"])] = shared[int(v.text)] if cell.get("t")=="s" else v.text
            sample = fields.get("A","")
            if not re.fullmatch(r"(HG|NA)\d{5}",sample): continue
            assert sample not in result and fields["E"].strip()
            result[sample] = fields["E"].strip()
    assert len(result)==1242 and sum(v!="not predicted" for v in result.values())==943
    return result


def ancestry(jar, build):
    with zipfile.ZipFile(jar) as z: tree = ET.fromstring(z.read("phylotree"+build+".xml"))
    neighbors = defaultdict(set)
    def connect(node):
        for child in node.findall("haplogroup"):
            a,b=node.get("name"),child.get("name")
            if a is not None:
                neighbors[a].add(b)
                neighbors[b].add(a)
            connect(child)
    connect(tree)
    # The distributed rCRS XML starts at H2a2a1. Root by the explicitly named
    # mitochondrial MRCA before using parent/descendant terms.
    assert "mt-MRCA" in neighbors
    ancestors = {"mt-MRCA": set()}
    stack = ["mt-MRCA"]
    while stack:
        a = stack.pop()
        for b in neighbors[a]:
            if b in ancestors: continue
            ancestors[b] = ancestors[a] | {a}
            stack.append(b)
    assert len(ancestors)==len(neighbors) and sum(map(len,neighbors.values()))==2*(len(ancestors)-1)
    return ancestors


def external(refs, path, build):
    publication = published_labels(refs/"independent-1000G-S1.xlsx")
    nodes = ancestry(refs/"haplogrep-2.4.0.jar",build)
    calls = {r["SampleID"]:r["Haplogroup"] for r in tsv(path)}
    assert len(calls)==1074
    matches = Counter()
    for sample in calls.keys() & publication.keys():
        paper, observed = publication[sample], calls[sample]
        if paper=="not predicted": result="publication_explicit_no_call"
        elif paper==observed: result="exact_literal"
        elif paper not in nodes or observed not in nodes: result="different_with_unrecognized_literal"
        elif paper in nodes[observed]: result="published_label_is_ancestor_in_checked_tree"
        elif observed in nodes[paper]: result="new_label_is_ancestor_in_checked_tree"
        else: result="different_branches_in_checked_tree"
        matches[result] += 1
    return dict(publication_rows=len(publication), publication_assigned=943,tool_inputs=len(calls),
                shared_sample_identifiers=sum(matches.values()), shared_by_comparison=dict(matches),
                external_method="Diroma et al. mt-classifier, RSRS, PhyloTree 15; independent exome-derived assemblies.")


def cli_versus_library(metrics, direct, more):
    results = {}
    for metric, source, case in [("kulczynski",direct,"phase1_build17"),("hamming",more,"phase1_hamming"),
                                 ("jaccard",more,"phase1_jaccard")]:
        ranker={r["sample"]:r for r in tsv(metrics/("17-"+metric+".tsv"))}
        observed=tsv(source/("2.4.0-"+case)/"report.tsv")
        assert set(ranker)=={r["SampleID"] for r in observed} and len(observed)==1074
        errors=[abs(float(r["Quality"])-float(ranker[r["SampleID"]]["value"])) for r in observed]
        equal=sum(r["Haplogroup"]==ranker[r["SampleID"]]["first"] for r in observed)
        assert equal==len(observed) and max(errors)<=0.000050001
        results[metric]=dict(samples=len(observed),first_labels_identical=equal,all_scores_within_report_rounding=True,
                             maximum_absolute_error=max(errors))
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("refs","metrics","direct","out"): ap.add_argument(key,type=Path)
    ap.add_argument("--pdftotext",default="pdftotext")
    ap.add_argument("--additional-original",type=Path,help="Location of the Hamming and Jaccard CLI controls if staged separately")
    a=ap.parse_args()
    consensus=paper_table(a.refs/"HaploGrep2-supplement.pdf",a.pdftotext)
    archive = next(a.refs.glob("ALL.chrMT.phase1_samtools*.vcf.gz"))
    official = gzip.decompress(archive.read_bytes())
    assert official==gzip.decompress((a.refs/"test-data/vcf/ALL.chrMT.phase1.vcf.gz").read_bytes())
    out=dict(status="PASS",independent_archive_decompressed_vcf_sha256=hashlib.sha256(official).hexdigest(),
        official_and_example_decompressed_byte_identical=True,method_paper_doi="10.1093/nar/gkw233",
        supplemented_builds={b:metric_comparison(a.metrics,consensus,b) for b in ("16","17")},
        original_cli_and_library_agreement=cli_versus_library(a.metrics,a.direct,a.additional_original or a.direct),
        independent_paper_doi="10.1186/1471-2164-15-S3-S2",
        independent_cohort={b:external(a.refs,a.direct/("2.4.0-phase1_build"+b)/"report.tsv",b) for b in ("15","17")})
    with a.out.open("x") as stream:stream.write(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
