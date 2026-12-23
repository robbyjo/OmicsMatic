"""Prepare the public P032 RNA counts and check the separate chromatin PCA source."""
import csv
import gzip
import hashlib
import io
import zipfile
from pathlib import Path


COUNTS_SHA256 = "270f0a1ecfcdfb6732398a7c71210ebe7406d0624c0951ec4e5d980778bb7aa5"
SCRIPTS_SHA256 = "76920639f2941c920ef1ed46c7fc2924dd1e4bfe0955b08e66bda24ee1fc9d78"
RNA_SCRIPT = "Statistical_analyses/03_DESeq2_MED_KO_bulk_RNAseq.R"
PCA_SCRIPT = "Statistical_analyses/09_DESeq2_Teff_H3K4me1-3_SELA_treated.R"
ANNOTATIONS = ["", "Geneid", "Chr", "Start", "End", "Strand", "Length"]


def _pinned(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}. Restore the original P032 input.")
    return data


def _check_scripts(archive):
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        rna = z.read(RNA_SCRIPT)
        pca = z.read(PCA_SCRIPT)
    source = rna.decode("utf-8").splitlines()
    if ('"dedup_counts_all.csv"' not in source[17]
            or "-Geneid, -Chr, -Start, -End, -Strand, -Length" not in source[19]
            or 'column_to_rownames("...1")' not in source[20]):
        raise ValueError("P032 bulk RNA import differs from the expected script at lines 18–21")

    source = pca.decode("utf-8").splitlines()
    calls = []
    for first, last, batch, design, group in (
        (470, 482, "Donor", "~Donor + KO", "Donor"),
        (558, 576, "Batch", "~Batch + Stim", "Stim"),
    ):
        # Exclude commented options, including returnData in the second call.
        code = " ".join(" ".join(line.partition("#")[0] for line in source[first-1:last]).split())
        expected = (
            f"design = {design})",
            "norm_dds_total <- vst(dds_total)",
            "assay(norm_dds_total) <- limma::removeBatchEffect(assay(norm_dds_total), "
            f"norm_dds_total${batch})",
            f'plotPCA( norm_dds_total, intgroup = c("KO", "{group}")',
        )
        for fragment in expected:
            if fragment not in code:
                raise ValueError(f"Missing P032 source evidence on lines {first}–{last}: {fragment}")
        calls.append({"lines": [first, last], "design": design, "transform": "vst(dds_total)",
                      "removeBatchEffect": batch, "intgroup": ["KO", group]})
    return {
        "rna_import": {"member": RNA_SCRIPT, "sha256": hashlib.sha256(rna).hexdigest(),
                       "lines": [18, 21]},
        "chromatin_pca": {"member": PCA_SCRIPT, "sha256": hashlib.sha256(pca).hexdigest(),
                          "calls": calls},
    }


def prepare(counts_gz: Path, scripts_zip: Path, dest: Path) -> dict:
    """Write all P032 GEO rows and columns in source order into an empty directory."""
    scripts = _check_scripts(_pinned(scripts_zip, SCRIPTS_SHA256))
    compressed = _pinned(counts_gz, COUNTS_SHA256)
    counts, metadata = dest / "counts.tsv", dest / "metadata.tsv"
    genes = set()
    zero_rows = 0
    with gzip.open(io.BytesIO(compressed), "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader)
        samples = header[len(ANNOTATIONS):]
        if header[:len(ANNOTATIONS)] != ANNOTATIONS or len(samples) != 96 or len(set(samples)) != 96:
            raise ValueError("Expected the P032 annotation columns and 96 unique GEO library names")
        with metadata.open("x", encoding="utf-8", newline="") as out:
            out.write("sample\tdonor\tcell\tstate\tlabel\n")
            for sample in samples:
                # Additional suffixes (_1 or _3) remain part of the unique sample identifier.
                donor, cell, state, label, *_ = sample.split("_")
                out.write("\t".join((sample, donor, cell, state, label)) + "\n")
        with counts.open("x", encoding="utf-8", newline="") as out:
            out.write("gene\t" + "\t".join(samples) + "\n")
            for row in reader:
                if len(row) != len(header) or not row[0] or row[0] != row[1] or row[0] in genes:
                    raise ValueError(f"Invalid P032 row or gene identifier at line {reader.line_num}")
                genes.add(row[0])
                values = row[len(ANNOTATIONS):]
                if not all(value.isdecimal() for value in values):
                    raise ValueError(f"Expected nonnegative integer counts at line {reader.line_num}")
                zero_rows += all(value == "0" for value in values)
                out.write(row[0] + "\t" + "\t".join(values) + "\n")
    if len(genes) != 61852 or zero_rows != 28810:
        raise ValueError("Expected 61,852 P032 genes including 28,810 all-zero rows")

    outputs = {}
    for path in (counts, metadata):
        with path.open("rb") as stream:
            outputs[path.name] = hashlib.file_digest(stream, "sha256").hexdigest()
    return {
        "paper": "P032", "article": "https://doi.org/10.1038/s41586-024-08314-y",
        "scope": "Independent sample PCA control on the paper's human bulk RNA counts. "
                 "The authors' plotPCA calls used separate chromatin peak counts. "
                 "This control does not reproduce those analyses.",
        "version_limitations": "The paper reports DESeq2 1.32.0 and R 4.1.0 for differential "
                               "testing of bulk RNA and chromatin peaks. Script 09 does not "
                               "pin the DESeq2 or limma versions for PCA.",
        "accession": "GSE276096",
        "geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276096",
        "counts_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276096/suppl/"
                      "GSE276096_dedup_counts_all.csv.gz",
        "counts_sha256": COUNTS_SHA256,
        "scripts_url": "https://zenodo.org/records/13924126/files/Statistical_analyses.zip",
        "scripts_sha256": SCRIPTS_SHA256, **scripts,
        "genes": len(genes), "samples": len(samples), "all_zero_genes": zero_rows,
        "metadata": "GEO column order. Donor, cell, state and label are the first four "
                    "underscore-separated fields of each original library name. No treatment assigned.",
        "output_sha256": outputs,
    }
