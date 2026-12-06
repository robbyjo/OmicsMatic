"""Recover the public P182 expected-count excerpt and compare two complete published DE tables."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
from zipfile import ZipFile

from bs4 import BeautifulSoup
import openpyxl


def workbook(path):
    book = openpyxl.load_workbook(io.BytesIO(path.read_bytes()), data_only=True, read_only=True)
    rows = iter(book.worksheets[0].values)
    fields = next(rows)
    return fields, [row for row in rows if row[0] is not None]


def prepare(archive, publisher, portal, dest):
    dest.mkdir(parents=True, exist_ok=False)
    with ZipFile(archive) as az:
        name, = [n for n in az.namelist() if "/3_Differential_gene_expression_analysis.ipynb" in n]
        contents = az.read(name)
        nb = json.loads(contents)
        cel = next(c for c in nb["cells"] if "head(counts_cartilage_filtered_no_outliers_counts)" in "".join(c.get("source", [])))
        assert "16993" in "".join(cel["outputs"][0]["data"]["text/plain"])
        html = BeautifulSoup("".join(cel["outputs"][1]["data"]["text/html"]), "html.parser")
        heading = [x.get_text(strip=True) for x in html.select("thead tr")[-1].find_all("th")]
        cols = [(i, sample) for i, sample in enumerate(heading) if sample and sample != "⋯"]
        cols = [(i, name) for i, name in cols if i > 0]
        rows = []
        for row in html.select("tbody tr"):
            values = [x.get_text(strip=True) for x in row.find_all(["td", "th"])]
            assert len(values) == len(heading)
            rows.append((values[0], [values[i] for i, _ in cols]))
        assert len(rows) == 6 and len(cols) == 20 and len({x[0] for x in rows}) == len(rows)
        assert all(v.replace(".", "", 1).isdigit() for _, values in rows for v in values)
        # The original sample-specific transcript lists are absent. Only expected_count is selected.
        with (dest / "rsem-list.txt").open("x") as paths:
            for j, (_, sample) in enumerate(cols):
                assert Path(sample).name == sample and "." not in sample
                target = dest / (sample + ".rsem.genes.results")
                paths.write(str(target.resolve()) + "\n")
                with target.open("x") as out:
                    out.write("gene_id\ttranscript_id(s)\texpected_count\n")
                    for gene, numeric in rows:
                        out.write("\t".join((gene, "not_deposited", numeric[j])) + "\n")
        with (dest / "displayed-counts.tsv").open("x") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["gene_id"] + [sample for _, sample in cols])
            for gene, values in rows:
                writer.writerow([gene] + values)
        filter_name, = [n for n in az.namelist() if "/1_Filtering_lowly_expressed_genes" in n]
        filter_text = az.read(filter_name)
    field1, paper = workbook(publisher)
    field2, web = workbook(portal)
    assert field1 == field2 and len(field1) == 15
    cell_errors = sum(a != b for x, y in zip(paper, web) for a, b in zip(x, y))
    gene = {}
    for row in paper:
        key = row[0]
        info = row[1:10]
        if gene.setdefault(key, info) != info:
            raise ValueError("Annotation copies disagree on statistical results")
    results = Counter("up" if v[0] > 0 else "down" for v in gene.values() if v[6] < 0.05)
    if len(paper) != len(web) or cell_errors or len(gene) != 16993 or results != {"up":3304, "down":3485}:
        raise ValueError("The independent releases or published TREAT totals differ")
    return dict(excerpt_genes=len(rows), excerpt_samples=len(cols), excerpt_values=len(rows) * len(cols),
                filtered_cohort_genes=16993, filtered_cohort_samples=498, all_source_rsem_files_available=False,
                source_notebooks={name.split("/")[-1]:sha256(contents).hexdigest(),
                                  filter_name.split("/")[-1]:sha256(filter_text).hexdigest()},
                publication_crosscheck=dict(unique_genes=len(gene), table_rows=len(paper), fields=len(field1),
                    ordered_equal_cells=len(paper) * len(field1), cell_discrepancies=cell_errors,
                    unique_TREAT_FDR_below_005_by_direction=results))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("archive", "publisher", "portal", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    data = prepare(a.archive, a.publisher, a.portal, a.out)
    (a.out / "preparation.json").write_text(json.dumps(data, indent=2) + "\n")
