"""Compare P106's 83 deposited gene-mask result files with the paper, supplement and Figure 5."""
import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
import json
import math
from pathlib import Path
import re
from xml.etree import ElementTree as ET
import zipfile

EXOME = 2.5e-6
ACROSS = EXOME / 83
MASKS = {f"{maf}_{func}" for maf in ("0.0001", "0.001", "0.01") for func in ("lof", "missense_lof", "missense_lof_synonymous")}


def workbook(path, wanted):
    """Read only populated cells, resolving the sheet name through workbook relationships."""
    with zipfile.ZipFile(path) as z:
        shared = ["".join(t.text or "" for t in item.findall(".//{*}t"))
                  for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheets = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        result = {}
        for s in sheets:
            name = s.get("name")
            if name not in wanted:
                continue
            rid = s.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            location = rels[rid]
            location = location.lstrip("/") if location.startswith("/") else "xl/" + location
            rows = []
            with z.open(location) as stream:
                for _, row in ET.iterparse(stream, events=("end",)):
                    if not row.tag.endswith("}row"):
                        continue
                    fields = {}
                    for cell in row.findall("{*}c"):
                        v = cell.find("{*}v")
                        if v is not None and v.text is not None:
                            col = re.sub(r"[0-9]+$", "", cell.get("r"))
                            fields[col] = shared[int(v.text)] if cell.get("t") == "s" else v.text
                    if fields:
                        rows.append((int(row.get("r")), fields))
                    row.clear()
            result[name] = rows
        if set(result) != set(wanted):
            raise ValueError(f"Workbook missing requested sheet in {path}")
        return result


def code(value, codes):
    # Spreadsheets store some PheCodes in numeric cells; preserve the original deposit string.
    return codes[Decimal(format(float(value), ".12g"))]


def association_map(rows, first, codes):
    result = {}
    for n, r in rows:
        if n < first:
            continue
        key = (code(r["B"], codes), str(int(float(r["C"]))), r["D"])
        if key in result:
            raise ValueError(f"Duplicate workbook association {key}")
        result[key] = tuple(float(r[col]) if r[col].lower() not in {"na", "nan"} else None for col in ("E", "F", "G"))
    return result


def cct(values):
    if any(p == 0 for p in values):
        return 0.
    if any(p == 1 for p in values):
        return min(1., min(values) * len(values))
    w = 1. / len(values)
    small = math.fsum((w / p) / math.pi for p in values if p < 1e-16)
    stat = small + math.fsum(w * math.tan((.5 - p) * math.pi) for p in values if p >= 1e-16)
    if stat > 1e15:
        return (1. / stat) / math.pi
    # Equivalent branches to Rmath pcauchy(..., lower.tail=TRUE). Upstream subtracts from 1.
    if abs(stat) <= 1:
        lower = .5 + math.atan(stat) / math.pi
    elif stat > 0:
        lower = 1. - math.atan(1. / stat) / math.pi
    else:
        lower = -math.atan(1. / stat) / math.pi
    return 1. - lower


def pretty_key(key):
    return "/".join(key)


def audit(args):
    refs = args.refs
    files = sorted(refs.glob("meta_*_all.txt"))
    codes = {Decimal(p.name[5:-8]): p.name[5:-8] for p in files}
    if len(codes) != 83:
        raise ValueError("All 83 publication tables are required")
    with zipfile.ZipFile(refs / "study-code.zip") as z:
        listed = z.read(next(n for n in z.namelist() if n.endswith("/phecodes.txt"))).decode().splitlines()
    s = workbook(refs / "tables.xlsx", ["STable3", "STable4", "STable4의 사본", "STable6"])
    f = workbook(refs / "figure5.xlsx", ["Figure5-A", "Figure5-B", "Figure5-C"])
    pheno = {code(row["A"], codes): row["B"] for n, row in s["STable3"] if n >= 6}
    assert set(pheno) == set(codes.values())
    main = association_map(s["STable4"], 5, codes)
    second = association_map(s["STable4의 사본"], 3, codes)
    plotted = association_map(f["Figure5-A"], 2, codes)
    assert main.keys() == second.keys() == plotted.keys()
    figure = defaultdict(list)
    for sheet in ("Figure5-B", "Figure5-C"):
        for n, row in f[sheet]:
            if n > 1:
                key = (code(row["E"], codes), str(int(float(row["A"]))), row["B"])
                figure[key].append(float(row["C"]))
    cohorts = Counter()
    for p, ukb, aou in main.values():
        uk = ukb is not None and ukb < EXOME
        ao = aou is not None and aou < EXOME
        cohorts["both" if uk and ao else "ukb_only" if uk else "aou_only" if ao else "neither"] += 1
    aggregate = Counter()
    cases = {}
    deposited_hits, recombined_hits = {}, {}
    table_dep, table_recomb = {}, {}
    native_expected = args.expected.open("w") if args.expected else None
    if native_expected:
        native_expected.write("phenotype\tchromosome\tgene\tdeposited_p\trecombined_p\tcomponents\n")
    try:
        for p in files:
            trait = p.name[5:-8]
            groups = defaultdict(dict)
            with p.open() as stream:
                reader = csv.reader(stream, delimiter="\t")
                if next(reader) != ["CHR", "GENE", "pval", "mask"]:
                    raise ValueError(p)
                for chrom, gene, raw, mask in reader:
                    aggregate["file_rows"] += 1
                    d = groups[(chrom, gene)]
                    if mask in d or mask not in MASKS | {"cauchy"}:
                        raise ValueError(f"Unexpected or repeated mask in {p}, {(chrom, gene, mask)}")
                    x = float(raw)
                    if mask == "cauchy" and not 0 <= x <= 1:
                        raise ValueError(f"Invalid reported Cauchy value: {p} {raw}")
                    d[mask] = x
            st = Counter()
            for (chrom, gene), d in groups.items():
                key = (trait, chrom, gene)
                dep = d.pop("cauchy")
                invalid = sum(not 0 <= p <= 1 for p in d.values())
                st["invalid_component_rows"] += invalid
                st["source_cct_rejected_genes"] += bool(invalid)
                calc = math.nan if invalid else cct(list(d.values()))
                # The deposited combined p was computed from unadjusted internally retained SKAT-O p-values.
                # The independently combined p here uses the precision and adjustments in published mask rows.
                recomb_close = math.isclose(dep, calc, rel_tol=1e-6, abs_tol=0)
                st["recomb_close_count"] += recomb_close
                st["partial_masks"] += len(d) < 9
                st["gene_tests"] += 1
                st["deposited_exome"] += dep < EXOME
                st["recombined_exome"] += calc < EXOME
                st["deposited_across"] += dep < ACROSS
                st["recombined_across"] += calc < ACROSS
                st["deposited_across_rounded"] += dep < 3e-8
                if key in main:
                    table_dep[key] = dep
                    table_recomb[key] = calc
                if dep < EXOME:
                    deposited_hits[key] = dep
                if calc < EXOME:
                    recombined_hits[key] = calc
                if key in figure:
                    st["figure_bc_matched_keys"] += 1
                    st["figure_bc_matched_rows"] += len(figure[key])
                    st["figure_bc_deposit_close"] += sum(math.isclose(v, dep, rel_tol=1e-6, abs_tol=0) for v in figure[key])
                    st["figure_bc_recombined_close"] += sum(math.isclose(v, calc, rel_tol=1e-6, abs_tol=0) for v in figure[key])
                if native_expected:
                    native_expected.write(f"{trait}\t{chrom}\t{gene}\t{dep!r}\t{calc!r}\t{len(d)}\n")
            aggregate.update(st)
            cases[trait] = dict(st)
    finally:
        if native_expected:
            native_expected.close()
    assert main.keys() == table_dep.keys()
    differences = [
        dict(association=pretty_key(k), supplementary_table=main[k], duplicate_sheet=second[k], figure5a=plotted[k])
        for k in main if main[k] != second[k]
    ]
    ancestry_counts = defaultdict(Counter)
    new_cross = []
    for n, row in s["STable6"]:
        if n < 5:
            continue
        if "A" in row:
            trait_label = row["A"].replace("\n", " ")
        eur, afr, amr, cross = (float(row[col]) for col in "CDEF")
        cnt = ancestry_counts[trait_label]
        cnt["reported_genes"] += 1
        for name, val in (("EUR", eur), ("AFR", afr), ("AMR", amr), ("cross_ancestry", cross)):
            cnt[name + "_significant"] += val < EXOME
        if cross < EXOME <= eur:
            new_cross.append(dict(trait=trait_label, gene=row["B"], eur=eur, afr=afr, amr=amr, cross=cross))
    def association_comparison(hits, values):
        return {
            "shared_at_exome": len(hits.keys() & main.keys()),
            "only_workbook_at_exome": sorted(map(pretty_key, main.keys() - hits.keys())),
            "only_deposit_derived_at_exome": sorted(map(pretty_key, hits.keys() - main.keys())),
            "shared_at_precision_1e_minus_6_across_all_237": sum(math.isclose(v[0], values[k], rel_tol=1e-6, abs_tol=0) for k, v in main.items())
        }
    qualified = lambda x: sum(x[0] < ACROSS for x in x.values())
    pleiotropic = Counter(g for _, _, g in main)
    figure_diff = Counter()
    for key, group in main.items():
        for col, a, b in zip(("meta", "ukb", "aou"), group, plotted[key]):
            if a is not None and b is not None:
                figure_diff[col + "_rounding_consistent"] += math.isclose(a, b, rel_tol=0.005, abs_tol=0)
    examples = {}
    for key in [("153", "5", "APC"), ("250.2", "7", "GIGYF1")]:
        examples[pretty_key(key)] = dict(workbook=main[key], figure5_a=plotted[key], figure5_bc=figure[key],
                                         deposited_cauchy=table_dep[key], recombined_adjusted_masks=table_recomb[key])
    return dict(
        status="PASS", paper="P106", pheno_files=len(files), threshold_exome=EXOME, threshold_83_traits=ACROSS,
        source_code_phenotype_list=dict(lines=len(listed), distinct=len(set(listed)), extra_codes=sorted(set(listed)-set(pheno)),
                                        missing_codes=sorted(set(pheno)-set(listed)), duplicate_entries=sorted(k for k,v in Counter(listed).items() if v>1)),
        publication=dict(phenotypes=len(pheno), supplementary_table4_rows=len(main), duplicate_sheet_same_keys=len(second),
                         duplicate_sheet_pvalues_exact=sum(x==second[k] for k,x in main.items()), figure5a_matching_keys=len(plotted),
                         figure5a_three_significant_digit_comparison=dict(figure_diff), figure5b_c_genes=len(figure), figure5b_c_rows=sum(map(len,figure.values())),
                         exome_significant=sum(x[0]<EXOME for x in main.values()), corrected=qualified(main),
                         rounded_corrected=sum(x[0]<3e-8 for x in main.values()), reported_fdr=83*20000*EXOME/len(main),
                         cohorts_at_exome=dict(cohorts), genes_at_least_five={g:n for g,n in sorted(pleiotropic.items()) if n>=5},
                         supplement_heading_quantity=273, main_vs_duplicate_discrepancies=differences,
                         figure5a_corrected=qualified(plotted), duplicate_sheet_corrected=qualified(second),
                         figure5a_ukb_significant=sum(p[1] is not None and p[1]<EXOME for p in plotted.values()),
                         figure5a_aou_significant=sum(p[2] is not None and p[2]<EXOME for p in plotted.values()),
                         ancestry_table=dict(ancestry_counts), new_cross_ancestry_signals=new_cross,
                         manuscript_counts=dict(exome=237,corrected=150,ukb=139,aou=46,neither=80),
                         result_value_rule="strict threshold on full workbook precision"),
        public_deposit=dict(aggregate), deposited_vs_supplement=association_comparison(deposited_hits, table_dep),
        recombined_vs_supplement=association_comparison(recombined_hits, table_recomb),
        figure_bc_unmatched_keys=len(figure)-aggregate["figure_bc_matched_keys"], examples=examples, per_phenotype=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--expected", type=Path, help="Optional private TSV with all gene tests for validation of a packaged implementation.")
    a = parser.parse_args()
    result = audit(a)
    a.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
