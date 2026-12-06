"""Prepare all public P157 human count and TPM rows for the original Broad QTL script.

Keep generated sample-level files private. Preserve identical X/Y PAR copies in
library denominators, and use distinct GENCODE 30 versioned transcript-model keys.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZipFile


def prepare(archive, gtf, dest):
    dest.mkdir(parents=True, exist_ok=False)
    features = defaultdict(list)
    with gzip.open(gtf, "rt") as fin:
        for ln in fin:
            fields = ln.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            gene = re.search(r'gene_id "([^"]+)"', fields[8]).group(1)
            key = gene.split(".")[0]
            name = re.search(r'gene_name "([^"]+)"', fields[8]).group(1)
            features[key].append((gene, name, fields))
    with ZipFile(archive) as z:
        files = {metric: next(n for n in z.namelist() if n.startswith("rna_" + metric + "_matrix"))
                 for metric in ("tpm", "count")}
        with gzip.GzipFile(fileobj=z.open(files["count"])) as fh:
            samples = fh.readline().rstrip(b"\r\n").split(b"\t")[1:]
            keys = [ln.split(b"\t", 1)[0].decode().split("_", 1)[0] for ln in fh]
        multip = Counter(keys)
        assert len(samples) == len(set(samples))
        for key, n in multip.items():
            assert len(features[key]) == n
            if n > 1:
                assert n == 2 and [v[2][0] for v in features[key]] == ["chrX", "chrY"]
        with (dest / "sample-to-participant.tsv").open("wb") as out:
            for sample in samples:
                out.write(sample + b"\t" + sample + b"\n")
        seen = set()
        with gzip.open(dest / "model.gtf.gz", "wt") as out:
            # Each single-transcript gene model has exactly its published whole-gene bounds.
            for k in keys:
                if k in seen:
                    continue
                seen.add(k)
                for gene, name, fields in features[k]:
                    out.write("\t".join(fields[:2] + ["transcript"] + fields[3:8] +
                              ['gene_id "%s"; gene_name "%s";' % (gene, name)]) + "\n")
        for metric, member in files.items():
            occurrences = Counter()
            duplicates = {}
            with ExitStack() as stack:
                raw = stack.enter_context(z.open(member))
                fin = stack.enter_context(gzip.GzipFile(fileobj=raw))
                fout = stack.enter_context(gzip.open(dest / (metric + ".gct.gz"), "wb"))
                assert fin.readline().rstrip(b"\r\n").split(b"\t")[1:] == samples
                fout.write(("#1.2\n%d\t%d\n" % (len(keys), len(samples))).encode())
                fout.write(b"Name\tDescription\t" + b"\t".join(samples) + b"\n")
                for idx, line in enumerate(fin):
                    label, values = line.rstrip(b"\r\n").split(b"\t", 1)
                    key, source_name = label.decode().split("_", 1)
                    assert key == keys[idx] and values.count(b"\t") + 1 == len(samples)
                    i = occurrences[key]
                    if multip[key] > 1:
                        digest = hashlib.sha256(values).hexdigest()
                        assert duplicates.setdefault(key, digest) == digest
                    gene = features[key][i][0]
                    occurrences[key] += 1
                    fout.write(gene.encode() + b"\t" + source_name.encode() + b"\t" + values + b"\n")
            assert occurrences == multip
    (dest / "preparation.json").write_text(json.dumps(dict(source_gene_rows=len(keys), distinct_unversioned_genes=len(multip),
        samples=len(samples), identical_PAR_pairs=sum(n == 2 for n in multip.values()),
        source="E-GEAD-759", annotation="GENCODE human v30 gene bounds, represented as one transcript per gene"), indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "gtf", "out"):
        p.add_argument("--" + arg, type=Path, required=True)
    a = p.parse_args()
    prepare(a.archive, a.gtf, a.out)
