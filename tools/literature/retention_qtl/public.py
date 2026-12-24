# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare P193 public PI regressions with R and reconcile two figure rosters with Table S1."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import tarfile
import tempfile
import xml.etree.ElementTree as ET
import zipfile


FIGURES = "irQTL.figs.tar.gz"
SUPPLEMENT = "P193-mmc2.xlsx"
SOURCES = {
    FIGURES: ("https://zenodo.org/api/records/15653211/files/irQTL.figs.tar.gz/content",
              "f68aab155661d7e6a307c073619729452f8c6e274dcb90b3b1855d798adaa9d1"),
    SUPPLEMENT: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc2.xlsx",
                 "b5cd213eaadb4f77926c13e54ca0ead0967082eb238ea1dd529fdc7f354d330c"),
}
# Fig 3C tests the same SNP at two introns. A plotted comparison need not be a Table S1 lead.
PAIRS = {
    "fig1c/input.txt": (573, "Thyroid", "XAB2", "chr19_7623290_7623730_-", "chr19_7623728_T_C_b38"),
    "fig2b/input.ir.txt": (320, "Heart_Left_Ventricle", "XAB2", "chr19_7623290_7623730_-", "chr19_7623728_T_C_b38"),
    "fig3c/intron3.txt": (559, "Thyroid", "ABO", "chr9_133258133_133259818_-", "chr9_133258141_G_A_b38"),
    "fig3c/intron4.txt": (534, "Thyroid", "ABO", None, None),
    "figS7c/input.irqtl.txt": (582, "Artery_Tibial", "FYCO1", "chr3_45919066_45919412_-", "chr3_45919070_T_A_b38"),
}
FIELDS = ("n", "df", "beta", "se", "t", "p", "log_p")
# Rscript on Windows expects the -e expression on one line. Use raw PI, no logit, no adjustment.
R_FIT = (
    "d<-read.table(file('stdin'),header=TRUE,sep='\\t');"
    "fit<-lm(pi~snp,data=d);"
    "row<-coef(summary(fit))['snp',];"
    "lp<-log(2)+pt(-abs(row[3]),df.residual(fit),log.p=TRUE);"
    "cat(paste(sprintf('%.17g',c(nobs(fit),df.residual(fit),row,lp)),collapse='\\t'),'\\n',sep='')"
)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def figure_inputs(path):
    requested = set(PAIRS) | {"figS1/input.txt", "figS4/input.txt"}
    requested |= {key.split("/")[0] + "/plot.R" for key in requested}
    data = {}
    with tarfile.open(path, "r|gz") as archive:
        for f in archive:
            if f.name.startswith("z77-zenodo2/"):
                name = f.name.removeprefix("z77-zenodo2/")
                if name in requested:
                    assert f.isfile() and name not in data
                    data[name] = archive.extractfile(f).read()
    assert set(data) == requested
    return data


def supplement(path):
    tag = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    table = {}
    with zipfile.ZipFile(path) as z:
        strings = ["".join(node.text or "" for node in s.iter(tag+"t"))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in z.namelist() else []
        for _, row in ET.iterparse(z.open("xl/worksheets/sheet1.xml")):
            if row.tag != tag+"row":
                continue
            number = int(row.get("r"))
            if number >= 6:
                fields = {}
                for cell in row.iter(tag+"c"):
                    value = cell.findtext(tag+"v")
                    if cell.get("t") == "s":
                        value = strings[int(value)]
                    if cell.get("t") == "inlineStr":
                        value = "".join(t.text or "" for t in cell.iter(tag+"t"))
                    fields[cell.get("r").rstrip("0123456789")] = value
                if number == 6:
                    assert [fields[x] for x in "ABCDEFH"] == [
                        "Tissue", "Intron", "Gene", "Variant", "p-value", "Effect_size", "covariate_adjusted_p-value"]
                else:
                    key = (fields["A"], fields["B"], fields["D"])
                    assert key not in table
                    table[key] = (fields["C"], float(fields["E"]), float(fields["F"]), float(fields["H"]))
            row.clear()
    assert len(table) == 31035
    return table


def tsv(data):
    yield from csv.DictReader(io.StringIO(data.decode("utf8")), delimiter="\t")


def compare_s4(data, table):
    figure = {}
    for row in tsv(data["figS4/input.txt"]):
        key = (row["Tissue"], row["Intron"], row["Variant"])
        assert key not in figure
        figure[key] = (row["Gene"], float(row["p-value"]), float(row["Effect size"]))
    single = {key for key in table if "," not in key[1]}
    assert len(single) == 30565 and single == figure.keys()
    differences = []
    delta = Counter()
    for key, (gene, p, effect) in figure.items():
        name, raw, beta, _ = table[key]
        if name != gene:
            differences.append(dict(tissue=key[0], intron=key[1], variant=key[2], table_gene=name, figure_gene=gene))
        for field, a, b in (("p", p, raw), ("effect", effect, beta)):
            assert math.isclose(a, b, rel_tol=1e-12, abs_tol=0), (field, key)
            delta[field] += int(a != b)
    assert len(differences) == 2 and all(x["table_gene"] == "45903" and x["figure_gene"] == "SEPT3" for x in differences)
    return dict(figure_rows=len(figure), distinct_introns=len({k[1] for k in figure}),
                omitted_repeated_strands=len(table)-len(figure), matching_event_keys=len(single),
                gene_disagreements=differences, numeric_nonidentical_within_tolerance=dict(delta),
                numeric_relative_tolerance=1e-12)


def compare_s1(data, table):
    points = [(float(r["old"]), float(r["new"])) for r in tsv(data["figS1/input.txt"])]
    available = [(raw, adj) for _, raw, _, adj in table.values() if not math.isnan(adj)]
    assert len(points) == len(available) == 30872
    # Figure S1 publishes just the two p-values, without keys. Compare multiplicities at printed precision.
    def pairs(values):
        return Counter((format(a, ".7g"), format(b, ".7g")) for a, b in values)

    assert pairs(points) == pairs(available)
    def correlation(values):
        axes = zip(*[(-math.log10(a+1e-320), -math.log10(b+1e-320)) for a, b in values])
        return statistics.correlation(*axes)

    r = correlation(points)
    from_table = correlation(available)
    assert math.isclose(r, from_table, abs_tol=1e-12, rel_tol=0) and round(r, 2) == 0.95
    return dict(paired_observations=len(points), table_nan_adjusted=len(table)-len(available),
                matching_pair_multiset_significant_digits=7, figure_correlation=r, table_correlation=from_table,
                plotted_label=0.95, transformation="-log10(p + 1e-320)")


def regression(args, source, raw, table, directory):
    n, tissue, gene, intron, variant = PAIRS[source]
    ro = subprocess.run([args.rscript, "--vanilla", "-e", R_FIT], input=raw, cwd=directory, capture_output=True,
                        check=True, timeout=90, env=dict(os.environ, LC_ALL="C", LANG="C"))
    assert not ro.stderr.strip(), ro.stderr[:200]
    expected = dict(zip(FIELDS, map(float, ro.stdout.split()), strict=True))
    assert expected["n"] == n and expected["df"] == n-2
    path = directory / "pairs.tsv"
    path.write_bytes(raw)
    dest = directory / "native"
    subprocess.run([args.java, "-jar", args.jar.resolve(), "study-stats", "retention-qtl",
                    "--source", "pairs", "--input", path, "--out", dest, "--no-config", "--no-log"],
                   cwd=directory, timeout=120, check=True)
    (fit,) = tsv((dest / "fits.tsv").read_bytes())
    assert fit["status"] == "ok", source
    actual = {key: float(fit[key]) for key in FIELDS}
    for key, value in expected.items():
        assert math.isfinite(value) and math.isfinite(actual[key])
        if key in ("n", "df"):
            assert value == actual[key]
        else:
            # Use relative error even at the smallest p-value (approximately 1.75e-243).
            tolerance = 1e-9 if key == "p" else 1e-11
            assert math.isclose(value, actual[key], rel_tol=tolerance, abs_tol=0), (source, key, value, actual[key])
    def matches(p, beta):
        return (format(p, ".7g") == format(expected["p"], ".7g")
                and format(beta, ".7g") == format(expected["beta"], ".7g"))

    matches_s1 = [key for key, (symbol, p, beta, _) in table.items()
                  if key[0] == tissue and gene == symbol and matches(p, beta)]
    if intron:
        assert matches_s1 == [(tissue, intron, variant)], source
        lead = dict(intron=intron, variant=variant, published_p=table[matches_s1[0]][1],
                    published_beta=table[matches_s1[0]][2])
    else:
        assert not matches_s1
        lead = "No matching thyroid ABO lead in Table S1. Figure 3C compares both introns at the same SNP."
    return dict(source=source, tissue=tissue, gene=gene, table_s1=lead, r_lm=expected, java=actual)


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O to preserve verification checks")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("refs", "rscript", "java", "jar", "out"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    for field in ("java", "rscript"):
        path = getattr(args, field)
        if path.is_file():
            setattr(args, field, path.resolve())
    sources = {}
    for name, (url, sha) in SOURCES.items():
        path = args.refs / name
        assert digest(path) == sha, name
        sources[name] = dict(url=url, bytes=path.stat().st_size, sha256=sha)
    data = figure_inputs(args.refs / FIGURES)
    table = supplement(args.refs / SUPPLEMENT)
    report = dict(sources=sources, jar_sha256=digest(args.jar), verifier_sha256=digest(Path(__file__)),
                  members={k: hashlib.sha256(v).hexdigest() for k, v in data.items()},
                  figure_s1=compare_s1(data, table), figure_s4=compare_s4(data, table), regressions=[])
    args.out.mkdir()
    for source in PAIRS:
        with tempfile.TemporaryDirectory(dir=args.out.resolve()) as directory:
            report["regressions"].append(regression(args, source, data[source], table, Path(directory)))
    result = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    with (args.out / "public.json").open("x", encoding="utf8") as fd:
        fd.write(result+"\n")
    print("Verified five R regressions, Figure S1 paired p-values and Figure S4 event records.")


if __name__ == "__main__":
    main()
