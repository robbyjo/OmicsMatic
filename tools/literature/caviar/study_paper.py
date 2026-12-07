"""Audit the four original P104 workbooks, deposited fine-mapping code and public Synapse inventory."""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path
import xml.etree.ElementTree as ET


def sheets(path):
    with zipfile.ZipFile(path) as x:
        shared = ET.fromstring(x.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in v.iter() if t.tag.endswith("}t")) for v in shared]
        wb = ET.fromstring(x.read("xl/workbook.xml"))
        rel = {r.get("Id"):r.get("Target") for r in ET.fromstring(x.read("xl/_rels/workbook.xml.rels"))}
        for sheet in wb.findall(".//{*}sheet"):
            key = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            name = rel[key]
            target = name.lstrip("/") if name.startswith("/") else "xl/"+name
            data = []
            for row in ET.fromstring(x.read(target)).findall(".//{*}sheetData/{*}row"):
                values = []
                for cell in row.findall("{*}c"):
                    val = cell.findtext("{*}v")
                    if val is not None:
                        values.append(strings[int(val)] if cell.get("t") == "s" else val)
                if values:
                    data.append(values)
            yield sheet.get("name"), data


def run(a):
    work = a.work
    coverage = {}
    for sheet, rows in sheets(work/"s1.xlsx"):
        assert rows[0] == ["Cohort", "Cell", "Sample size"]
        coverage[sheet.lower()] = set(r[1] for r in rows[1:])
    groups = {}
    for _, rows in sheets(work/"s4.xlsx"):
        for v in rows:
            if v[0] in ["Class","Subclass"]:
                assert v[1:] == ["# genes","Mean credible set size","Median credible set size","Std. dev. of credible set size"]
                group = v[0].lower()
                groups[group] = {}
                continue
            name, n, mean, med, sd = v
            assert name in coverage[group] and name not in groups[group] and int(n)>0 and float(mean)>=1 and int(med)>=1
            groups[group][name] = dict(genes=int(n), mean=float(mean), median=int(med), sd=float(sd))
    summaries = {}
    for group, records in groups.items():
        medians = [r["median"] for r in records.values()]
        bounds = [min(medians), max(medians)]
        expected = [10,22] if group=="class" else [10,30]
        if bounds != expected:
            raise ValueError("Median range differs from the paper")
        summaries[group] = dict(reported_cell_rows=len(records), atlas_cells=len(coverage[group]),
            absent_from_finemapping_table=sorted(coverage[group]-records.keys()),
            gene_cell_entries=sum(r["genes"] for r in records.values()), published_median_range=bounds,
            extremes={str(n):[cell for cell,r in records.items() if r["median"]==n] for n in bounds}, rows=records)
    cols5 = list(sheets(work/"supp5.xlsx"))[0][1][0]
    cols6 = list(sheets(work/"supp6.xlsx"))[0][1][0]
    assert cols5 == ["cell_cis","cell_trans","gene","disease","ppH4"]
    assert cols6 == ["Locus number","cell","gene","disease"]
    files = {"MOESM4":"cell type sample sizes, described by supplementary-table label 4",
             "MOESM5":"intersections of cis and trans results, described by label 3",
             "MOESM6":"multigene colocalization loci, described by label 2",
             "MOESM7":"credible set size summaries, described by label 1"}
    members = {}
    with zipfile.ZipFile(work/"study-code.zip") as z:
        for n in z.namelist():
            if "/eQTL/finemap/" in n and not n.endswith("/"):
                members[n.split("/")[-1]] = hashlib.sha256(z.read(n)).hexdigest()
        assert "run_CAVIAR_proxy.sh" in members and "convert_plink_R_to_matrix_for_finemap.pl" in members
        assert not any(name.endswith(("_caviar_set","_caviar_post","_finemapping_result")) for name in z.namelist())
    entities = json.loads((work/"synapse-tree.json").read_bytes())
    assert not any("finemap" in r["name"].lower() or "caviar" in r["name"].lower() for r in entities)
    result = dict(status="PASS", P104_DOI="10.1038/s41588-026-02733-5", quantitative=summaries,
        workbook_contents=files, original_archive_members=members,
        published_code_commit="71323f6bb1354888f4998bbd72b515d8253bd5f8", public_synapse_entities_in_result_folder=len(entities),
        mapped_locus_scope="Released gene-by-cell summary counts and distribution statistics. No per-locus PIP, set membership or study-cohort LD matrix found in the cited code archive and indexed result folder.")
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    run(p.parse_args())
