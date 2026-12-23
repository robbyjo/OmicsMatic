"""P032 GENCODE v41 and GEO control for the published gene-name join."""
import csv
import gzip
import hashlib
import io
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path


GTF_SHA256 = "5d226e52471e8a5de7090739b45c25c7045378c1f1d207d224dbd59dfb710704"
COUNTS_SHA256 = "270f0a1ecfcdfb6732398a7c71210ebe7406d0624c0951ec4e5d980778bb7aa5"
SCRIPTS_SHA256 = "76920639f2941c920ef1ed46c7fc2924dd1e4bfe0955b08e66bda24ee1fc9d78"
SCRIPT_SHA256 = "ca685105b664d328605b26e05243160d666dbaa1b04cc397868af9608e291754"
SCRIPT = "Statistical_analyses/03_DESeq2_MED_KO_bulk_RNAseq.R"
ANNOTATIONS = ["", "Geneid", "Chr", "Start", "End", "Strand", "Length"]
VERSION = re.compile(r"\.\d+(?=(?:_PAR_Y)?$)")


def _pinned(path, digest):
    payload = path.read_bytes()
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError(f"Restore the original {path.name}. SHA-256 differs from the reference.")
    return payload


def _check_script(payload):
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        script = archive.read(SCRIPT)
    if hashlib.sha256(script).hexdigest() != SCRIPT_SHA256:
        raise ValueError("Unexpected P032 script 03")
    lines = script.decode("utf-8").splitlines()
    expected = {
        18: 'counts_all <- read_delim(paste0(rna_path, "dedup_counts_all.csv"))',
        20: 'count_mat <- dplyr::select(counts_all, -Geneid, -Chr, -Start, -End, -Strand, -Length) %>%',
        21: 'column_to_rownames("...1") %>% as.matrix()',
        25: 'txdb = rtracklayer::import(paste0(public_data_path,"gencode.v41.basic.annotation.gtf")) %>%',
        26: 'as.data.frame %>%',
        27: 'as_tibble %>%',
        28: 'dplyr::select(gene_id, gene_name) %>%',
        29: 'distinct',
        139: 'deseq_output <- bind_rows(deseq_output, res_df_Teff_rest, res_df_Treg_rest, '
             'res_df_Teff_stim, res_df_Treg_stim)',
        144: 'deseq_output_names <- left_join(deseq_output, txdb, by="gene_id")',
    }
    for i in (125, 129, 133, 137):
        expected[i] = 'tibble::rownames_to_column("gene_id")'
    for i, text in expected.items():
        if lines[i-1].strip() != text:
            raise ValueError(f"P032 script differs at line {i}")
    return sorted(expected)


def _annotation(payload):
    # The pinned release uses quoted, semicolon-terminated gene IDs and names.
    # Include every feature. A gene-only filter changes the script's semantics.
    feature_counts = Counter()
    pairs = {}
    with gzip.open(io.BytesIO(payload), "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Expected nine fields at GTF line {number}")
            feature_counts[fields[2]] += 1
            attributes = "; " + fields[8]
            key = []
            for name in ('; gene_id "', '; gene_name "'):
                before, sep, after = attributes.partition(name)
                value, end, rest = after.partition('";')
                if not sep or not end or not value or '"' in value or name in ";" + rest:
                    raise ValueError(f"Missing or ambiguous gene attribute at GTF line {number}")
                key.append(value)
            pairs[tuple(key)] = None
    if not feature_counts["gene"] or not feature_counts["exon"]:
        raise ValueError("Expected complete GENCODE v41 feature rows")
    return pairs, feature_counts


def _write_control(payload, dest, names):
    # Removing numeric versions is diagnostic only. Keep the _PAR_Y suffix.
    stems = {VERSION.sub("", key) for key in names}
    ids = set()
    unmatched = version_only = expanded = all_zero = 0
    with (gzip.open(io.BytesIO(payload), "rt", encoding="utf-8-sig", newline="") as stream,
          (dest / "results.tsv").open("x", encoding="utf-8", newline="") as source,
          (dest / "expected-annotated.tsv").open("x", encoding="utf-8", newline="") as joined):
        rows = csv.reader(stream, strict=True)
        header = next(rows)
        samples = header[len(ANNOTATIONS):]
        if header[:len(ANNOTATIONS)] != ANNOTATIONS or len(samples) != 96 or len(set(samples)) != 96:
            raise ValueError("Expected the original GEO annotation columns and 96 distinct samples")
        columns = "\t".join(["gene_id", *samples])
        source.write(columns + "\n")
        joined.write(columns + "\tgene_name\n")
        for row in rows:
            if len(row) != len(header) or not row[0] or row[0] != row[1] or row[0] in ids:
                raise ValueError(f"Unexpected GEO row width or gene ID at line {rows.line_num}")
            key = row[0]
            ids.add(key)
            values = row[len(ANNOTATIONS):]
            if not all(x.isdecimal() for x in values):
                raise ValueError(f"Expected nonnegative integer counts at line {rows.line_num}")
            all_zero += all(x == "0" for x in values)
            original = "\t".join([key, *values])
            source.write(original + "\n")
            matches = names.get(key)
            if not matches:
                unmatched += 1
                version_only += VERSION.sub("", key) in stems
                matches = ["NA"]
            expanded += len(matches) - 1
            for label in matches:
                joined.write(original + "\t" + label + "\n")
    if len(ids) != 61852 or all_zero != 28810:
        raise ValueError("Expected all 61,852 genes including 28,810 all-zero rows")
    return dict(genes=len(ids), samples=len(samples), all_zero_genes=all_zero,
                matched=len(ids)-unmatched, unmatched=unmatched, version_only_matches=version_only,
                expanded_rows=expanded, output_rows=len(ids)+expanded)


def prepare(gtf_gz: Path, counts_gz: Path, scripts_zip: Path, dest: Path) -> dict:
    """Write independent UTF-8 controls into an existing, empty folder."""
    checked = _check_script(_pinned(scripts_zip, SCRIPTS_SHA256))
    counts = _pinned(counts_gz, COUNTS_SHA256)
    pairs, features = _annotation(_pinned(gtf_gz, GTF_SHA256))
    names = defaultdict(list)
    name_counts = Counter()
    with (dest / "expected-genes.tsv").open("x", encoding="utf-8", newline="") as out:
        out.write("gene_id\tgene_name\n")
        for gene_id, gene_name in pairs:
            out.write(gene_id + "\t" + gene_name + "\n")
            names[gene_id].append(gene_name)
            name_counts[gene_name] += 1
    control = _write_control(counts, dest, names)
    outputs = {}
    for name in ("expected-genes.tsv", "results.tsv", "expected-annotated.tsv"):
        with (dest / name).open("rb") as f:
            outputs[name] = hashlib.file_digest(f, "sha256").hexdigest()
    return {
        "paper": "P032", "article": "https://doi.org/10.1038/s41586-024-08314-y",
        "scope": "The authors joined distinct GTF gene ID and name pairs to differential "
                 "expression results. This control uses the original unfiltered count matrix "
                 "to check the same exact left join. It does not perform differential testing.",
        "gtf_url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/"
                   "gencode.v41.basic.annotation.gtf.gz",
        "gtf_sha256": GTF_SHA256, "accession": "GSE276096",
        "counts_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276096/suppl/"
                      "GSE276096_dedup_counts_all.csv.gz",
        "counts_sha256": COUNTS_SHA256,
        "scripts_url": "https://zenodo.org/records/13924126/files/Statistical_analyses.zip",
        "scripts_sha256": SCRIPTS_SHA256, "script": SCRIPT, "script_sha256": SCRIPT_SHA256,
        "script_lines_checked": checked, "feature_counts": dict(features),
        "records": features.total(), "unique_pairs": len(pairs), "distinct_gene_ids": len(names),
        "ambiguous_ids": sum(len(x) > 1 for x in names.values()),
        "duplicate_names": sum(n > 1 for n in name_counts.values()),
        "diagnostics": "Ambiguous IDs have multiple names. Duplicate names correspond to "
                       "multiple distinct IDs. Version-only matches count unmatched inputs "
                       "sharing a versionless ID with GENCODE. These rows remain unmatched.",
        **control, "output_sha256": outputs,
    }
