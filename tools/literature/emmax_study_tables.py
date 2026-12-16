"""Audit original published EMMAX association tables from three plant studies."""
import argparse
from collections import Counter,defaultdict
import hashlib
import json
import math
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Workbook:
    """Read original Excel rows by sheet name, including non-sequential workbook ids."""
    def __init__(self,path):
        self.zip=ZipFile(path)
        if "xl/sharedStrings.xml" in self.zip.namelist():
            root=ET.fromstring(self.zip.read("xl/sharedStrings.xml"))
            self.strings=["".join(node.itertext()) for node in root]
        else:
            self.strings=[]
        rels=ET.fromstring(self.zip.read("xl/_rels/workbook.xml.rels"))
        targets={r.get("Id"):r.get("Target") for r in rels}
        self.sheets={}
        for sheet in ET.fromstring(self.zip.read("xl/workbook.xml")).findall(".//{*}sheet"):
            target=targets[sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
            self.sheets[sheet.get("name")]=target.lstrip("/") if target.startswith("/") else "xl/"+target

    def rows(self,sheet):
        with self.zip.open(self.sheets[sheet]) as handle:
            for _,row in ET.iterparse(handle):
                if not row.tag.endswith("}row"):
                    continue
                cells={}
                for cell in row.findall("{*}c"):
                    value=cell.findtext("{*}v")
                    kind=cell.get("t")
                    if kind=="inlineStr":
                        value="".join(cell.itertext())
                    if value is not None:
                        cells[cell.get("r").rstrip("0123456789")]=self.strings[int(value)] if kind=="s" else value
                if cells:
                    yield int(row.get("r")),cells
                row.clear()


def p101(book):
    rows=[r for n,r in book.rows("Supplementary Table 20") if n>2 and r.get("F")]
    pav=[r for n,r in book.rows("Supplementary Table 21") if n>2 and r.get("F")]
    discrepancy=[abs(-math.log10(float(r["F"]))-float(r["G"])) for r in rows]
    marker=[r for r in pav if r["B"]=="SV16183000"]
    if len(marker)!=1:
        raise ValueError("Expected the single region-associated published PAV")
    cut={"snp":.05/1890542,"pav":.05/19492}
    return {"snp_peak_rows":len(rows),"pav_peak_rows":len(pav),"snp_threshold":cut["snp"],"pav_threshold":cut["pav"],
            "snp_peak_rows_below_threshold":sum(float(r["F"])<cut["snp"] for r in rows),
            "pav_peak_rows_below_threshold":sum(float(r["F"])<cut["pav"] for r in pav),
            "max_abs_neg_log10p_transform_difference":max(discrepancy),
            "S21_SV16183000":{"chromosome":marker[0]["D"],"position":marker[0]["E"],"p":float(marker[0]["F"]),
                               "reported_environments":int(marker[0]["G"]),"trait":marker[0]["A"]}}


def p102(book):
    details=defaultdict(list)
    for n,r in book.rows("Table S17"):
        if n>=7 and r.get("A","").isdigit():
            details[r["B"].strip(),r["C"].strip()].append(float(r["D"]))
    cross=[]
    for n,r in book.rows("Table S18"):
        if n>=14 and r.get("A","").isdigit() and "N" in r:
            cross.append((n,r["F"].strip(),r["C"].strip(),float(r["N"])))
    return details,cross


def p248(book):
    counts = Counter()
    distances = Counter()
    genes, markers, unplaced = set(), set(), set()
    for n, r in book.rows("Supplementary Table 30"):
        if n < 3 or not r.get("E"):
            continue
        same = r["B"] == r["F"]
        if not r["F"].isdigit():
            unplaced.add(r["F"])
        genes.add(r["A"])
        markers.add(r["E"])
        pos, start, end = (int(r[c]) for c in ("G", "C", "D"))
        distance = min(abs(pos - start), abs(pos - end))
        estimated = "cis" if same and distance <= 2_000_000 else "trans"
        counts[r["I"].strip().lower(), estimated] += 1
        if same:
            distances["same_contig_distance_equal" if int(r["H"]) == distance else "same_contig_distance_differs"] += 1
        else:
            distances["distinct_contig_distance_NA" if r.get("H") == "NA" else "distinct_contig_distance_present"] += 1

    residuals = []
    pairs = set()
    ns = Counter()
    for n, r in book.rows("Supplementary Table 39"):
        if n < 3 or not r.get("K"):
            continue
        p, z = float(r["K"]), float(r["O"])
        mapped = math.erfc(abs(z) / math.sqrt(2))
        residuals.append(abs(math.log10(p) - math.log10(mapped)))
        ns[int(r["M"])] += 1
        pairs.add((r["B"], r["C"]))
    return {"S30_rows": sum(counts.values()), "source_genes": len(genes), "source_eQTLs": len(markers),
            "observed_counts_by_reported_and_reconstructed_class": {" / ".join(k):v for k,v in sorted(counts.items())},
            "S30_distance_comparison": dict(sorted(distances.items())), "number_of_unplaced_eQTL_contigs": len(unplaced),
            "classification":"same chromosome and within 2,000,000 bases of either gene boundary, per article Methods",
            "source_units":"Table 30 headers assign kb to marker position and minimum distance. Their values are base-scale.",
            "S39_eQTL_input_p_rows":len(residuals), "S39_distinct_marker_gene_combinations":len(pairs),
            "S39_eqtl_p_recomputed_from_coloc_z_max_abs_log10_difference":max(residuals),
            "S39_eqtl_input_N_frequencies":dict(sorted(ns.items())),
            "S39_interpretation":"Released coloc script assigns eQTL p-values to dataset2. The conversion from its reported z score checks the published summary, without refitting expression."}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("p101","p102","p248","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    args=parser.parse_args()
    out={"input_sha256":{n:sha(getattr(args,n)) for n in ("p101","p102","p248")}}
    out["P101"]=p101(Workbook(args.p101))
    out["P248"]=p248(Workbook(args.p248))
    details,cross=p102(Workbook(args.p102))
    dictionary = {r["B"].strip().casefold():r["A"].strip() for n,r in Workbook(args.p102).rows("Table S 14")
                  if n>=7 and "B" in r}
    def compare(use_dictionary):
        scores = []
        candidates = Counter()
        equals = 0
        normalized = Counter()
        for n, gene, trait, reported in cross:
            key = dictionary.get(trait.casefold(),trait) if use_dictionary and (gene,trait) not in details else trait
            if key != trait:
                normalized[trait + " -> " + key] += 1
            options = details.get((gene,key),[])
            candidates[len(options)] += 1
            if options:
                scores.append(min(abs(math.log10(reported)-math.log10(p)) for p in options))
                equals += int(reported in options)
        return {"rows":len(cross),"gene_trait_pair_present":len(scores),"gene_trait_pair_absent":len(cross)-len(scores),
                "within_1e_minus_12_abs_log10_p":sum(d<1e-12 for d in scores), "identical_parsed_p":equals,
                "max_absolute_log10p_difference":max(scores,default=None),
                "candidate_S17_count_for_each_S18_row":dict(sorted(candidates.items())),
                "dictionary_substitutions":dict(sorted(normalized.items()))}
    out["P102"]={"S17_rows":sum(map(len,details.values())),"S17_gene_trait_pairs":len(details),
                 "S17_genes":len({k[0] for k in details}),"S17_traits":len({k[1] for k in details}),
                 "S18_integrated_rows":len(cross),"literal_trait_names":compare(False),
                 "Table14_trait_names":compare(True)}
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
