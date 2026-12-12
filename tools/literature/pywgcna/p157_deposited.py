"""Check deposited human RNA and protein expression using exact matching and no external packages."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from collections import Counter
from pathlib import Path
from statistics import median
import zipfile
import xml.etree.ElementTree as ET

ARCHIVE_SHA = "38b4bb48caa5c9dad4c0e885490bbe3cdd6484debc6e821284e7bf7fb9ad4d5c"
SUPPLEMENT_SHA = "ee856cad6eec326bf7c2b850846cf8dd24c3f6e8cf080aa0b568c8672eab24b8"


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def pearson(x, y):
    a, b = [], []
    for xi, yi in zip(x, y):
        if math.isfinite(xi) and math.isfinite(yi):
            a.append(xi)
            b.append(yi)
    if len(a) < 2:
        return len(a), None
    am, bm = math.fsum(a) / len(a), math.fsum(b) / len(b)
    a = [v-am for v in a]
    b = [v-bm for v in b]
    denom = math.sqrt(math.fsum(v*v for v in a)*math.fsum(v*v for v in b))
    return len(a), math.fsum(v*w for v,w in zip(a,b))/denom if denom else None


def workbook(path):
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as src:
        strings = ["".join(s.itertext()) for s in ET.fromstring(src.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(src.read("xl/worksheets/sheet3.xml")).findall(".//s:sheetData/s:row", ns)
        data = []
        for row in rows:
            fields = {}
            for c in row:
                value = c.findtext("s:v", default="", namespaces=ns)
                if c.get("t") == "s" and value:
                    value = strings[int(value)]
                col = "".join(x for x in c.get("r") if x.isalpha())
                fields[col] = value
            data.append(fields)
        if (data[0]["A"], data[0]["B"], data[0]["E"]) != ("gene_id", "gene_name", "median_tpm_jctf"):
            raise ValueError("Could not identify published Supplementary Data 2 columns")
        return [(r["A"], r["B"], float(r["E"])) for r in data[1:] if r.get("E") not in (None,"","NA")]


def opened_member(archive, prefix):
    names = [n for n in archive.namelist() if n.startswith(prefix)]
    if len(names) != 1:
        raise ValueError(f"Expected one member for {prefix}")
    return io.TextIOWrapper(gzip.GzipFile(fileobj=archive.open(names[0])), encoding="utf-8")


def write(path, names, records):
    with path.open("x", newline="", encoding="utf-8") as dst:
        w = csv.writer(dst, delimiter="\t", lineterminator="\n")
        w.writerow(names)
        w.writerows(records)


def compute(archive, supplement, out):
    if sha(archive) != ARCHIVE_SHA or sha(supplement) != SUPPLEMENT_SHA:
        raise ValueError("Input checksum differs from the two pinned original deposits")
    out.mkdir()
    pub = workbook(supplement)
    published_ids = {gid.split(".")[0] for gid, _, _ in pub}
    source_medians = {}
    with zipfile.ZipFile(archive) as src:
        with opened_member(src, "protein_npx_matrix_") as f:
            rows = csv.reader(f, delimiter="\t")
            proteins = next(rows)[1:]
            if len(set(proteins)) != len(proteins):
                raise ValueError("Duplicate protein sample names")
            px = {}
            for row in rows:
                if row[0] in px:
                    raise ValueError("Duplicate deposited protein symbol")
                px[row[0]] = [float(v) if v else math.nan for v in row[1:]]
        with opened_member(src, "rna_tpm_matrix_") as f:
            rows = csv.reader(f, delimiter="\t")
            samples = next(rows)[1:]
            if len(set(samples)) != len(samples):
                raise ValueError("Duplicate RNA sample names")
            protein_index = {x:i for i,x in enumerate(proteins)}
            paired = [(i, protein_index[x]) for i,x in enumerate(samples) if x in protein_index]
            gene_symbols, results = Counter(), {}
            for row in rows:
                ident, symbol = row[0].split("_", 1)
                gene_symbols[symbol] += 1
                if symbol not in px and ident not in published_ids:
                    continue
                values = [float(v) for v in row[1:]]
                if ident in published_ids:
                    if ident in source_medians:
                        raise ValueError("Duplicate stable RNA identifier")
                    source_medians[ident] = (median(values), median([values[i] for i,_ in paired]))
                if symbol in px:
                    n, r = pearson([values[i] for i,_ in paired], [px[symbol][j] for _,j in paired])
                    results[symbol] = (ident,symbol,n,r)
    unique = [v for k,v in sorted(results.items()) if gene_symbols[k] == 1]
    correlations = [r for _,_,_,r in unique if r is not None]
    write(out/"gene-correlations.tsv", ["ensembl_id","symbol","finite_donor_pairs","pearson_r"], unique)
    raw = []
    for ident, sym, expected in pub:
        measured = source_medians.get(ident.split(".")[0])
        raw.append((ident,sym,expected,*(measured or ("",""))))
    write(out/"published-medians.tsv",["source_ensembl_id","symbol","published_median_tpm","all_1019_donor_median","matched_998_donor_median"],raw)
    matched = [r for r in raw if r[3] != ""]
    medians = {}
    for column, name in [(3,"all_RNA_donors"),(4,"shared_RNA_and_protein_donors")]:
        errors = [abs(r[2]-r[column]) for r in matched]
        medians[name] = {"pairs":len(errors),"within_1e_minus_8":sum(e<=1e-8 for e in errors),
                         "within_TPM_release_precision_0.005":sum(e<=0.00500001 for e in errors),
                         "median_absolute_difference":median(errors),"maximum_absolute_difference":max(errors),
                         "pearson_r":pearson([r[2] for r in matched], [r[column] for r in matched])[1]}
    info = {"processed_zip_sha256":ARCHIVE_SHA,"supplementary_workbook_sha256":SUPPLEMENT_SHA,
            "rna_rows":sum(gene_symbols.values()),"rna_donors":len(samples),"protein_rows":len(px),"protein_donors":len(proteins),
            "paired_donors":len(paired),"common_symbols":len(results),"ambiguous_RNA_symbols_excluded":sorted(k for k in results if gene_symbols[k]>1),
            "unique_gene_pairs":len(unique),"finite_gene_correlations":len(correlations),
            "negative_correlations":sum(r<0 for r in correlations),"median_pearson_r":median(correlations),
            "min_and_max_finite_donor_pairs":[min(x[2] for x in unique),max(x[2] for x in unique)],
            "ABO":{"finite_donor_pairs":results["ABO"][2],"pearson_r":results["ABO"][3]},
            "published_median_rows":len(pub),"published_median_distinct_ids":len(published_ids),
            "published_median_comparison":medians}
    (out/"summary.json").write_text(json.dumps(info,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ["archive","supplement","out"]: parser.add_argument(k,type=Path)
    a=parser.parse_args();compute(a.archive,a.supplement,a.out)
