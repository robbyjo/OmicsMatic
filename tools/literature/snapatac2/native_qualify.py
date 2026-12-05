"""Qualify the packaged native CLI against public PBMC controls and release-specific boundaries.

The controls directory must already contain the 180-barcode PBMC region and direct
release outputs produced by the original-source control scripts. Run with the
numerical-comparison Python environment (NumPy/SciPy/h5py). Use fresh scratch.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

from native_compare import compare, read_rows


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def native(jar, version, inputs, directory, minimum, tsse, extra=(), expected=0):
    cmd = ["java", "-Xmx1g", "-jar", str(jar), "snapatac2", "qc-native",
           "--version", version, "--fragments", str(inputs/"fragments.tsv"),
           "--chrom-sizes", str(inputs/"chrom.sizes"), "--annotation", str(inputs/"genes.gff3"),
           "--min-fragments", str(minimum), "--min-tsse", str(tsse),
           "--bin-size", "500", "--out", str(directory), *extra]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != expected:
        raise RuntimeError(f"Exit {proc.returncode}; expected {expected}. {proc.stderr[-1000:]}")
    return directory/"results"


def study_spill(control, original, work, jar):
    """Duplicate source barcodes under a second namespace to force HTSJDK's disk path."""
    import scipy.io
    from scipy.sparse import vstack
    obs = control/"fragments.tsv"
    inputs = work/"spill-input"
    inputs.mkdir()
    for stem in ["genes.gff3", "chrom.sizes"]:
        (inputs/stem).symlink_to((control/stem).resolve())
    rows = 0
    with (inputs/"fragments.tsv").open("w") as out, obs.open() as src:
        for line in src:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            label = fields[3]
            for prefix in ("0-", "1-"):
                fields[3] = prefix + label
                out.write("\t".join(fields) + "\n")
                rows += 1
    assert rows > 150_000
    result = native(jar, "2.4.0", inputs, work/"spill-native", 500, 5)
    def get_columns(file):
        return [list(row.values()) for row in read_rows(file)]
    base = get_columns(original/"qc.tsv")
    dup = get_columns(result/"qc.tsv")
    assert dup == [[prefix+row[0], *row[1:]] for prefix in ("0-", "1-") for row in base]
    assert (result/"tile-chromosomes.tsv").read_bytes() == (original/"tile-chromosomes.tsv").read_bytes()
    labels = get_columns(original/"tile-barcodes.tsv")
    assert get_columns(result/"tile-barcodes.tsv") == [[p+r[0]] for p in ("0-", "1-") for r in labels]
    counts = scipy.io.mmread(original/"tiles.mtx.gz").tocsr()
    expanded = scipy.io.mmread(result/"tiles.mtx.gz").tocsr()
    assert (expanded != vstack([counts, counts], format="csr")).nnz == 0
    with gzip.open(original/"fragment-sizes.tsv.gz", "rt") as f:
        next(f); sizes = f.readlines()
    with gzip.open(result/"fragment-sizes.tsv.gz", "rt") as f:
        next(f); assert f.readlines() == [p+line for p in ("0-", "1-") for line in sizes]
    return {"duplicated_source_fragment_rows":rows, "barcodes":len(dup), "qc_rows_equal":True,
            "length_rows_equal":True, "both_tile_axes_equal":True,
            "tile_values_equal":True, "tile_nonzero_entries":expanded.nnz}


def legacy_bounds(jar, runtime, folder):
    """The BED parser is release-specific. Compare endpoint acceptance and errors."""
    version = "1.99.99.3"
    folder.mkdir()
    (folder/"genes.gff3").write_text("chr1\tref\ttranscript\t100\t300\t.\t+\t.\tID=test\n")
    (folder/"chrom.sizes").write_text("chr1\t2505\n")
    snippet = ("import sys,snapatac2 as s;s.pp.import_data(sys.argv[1],sys.argv[2],{'chr1':2505},"
               "output=sys.argv[3],min_num_fragments=0,min_tsse=0,backed=None,n_jobs=1)")
    outcomes = {}
    for count in (0, 1, 1000, 1001):
        (folder/"fragments.tsv").write_text(f"chr1\t10\t12\tA\t{count}\n")
        source = subprocess.run([str(runtime/version/"bin/python"), "-c", snippet, str(folder/"fragments.tsv"),
                                 str(folder/"genes.gff3"), str(folder/f"original-{count}.h5ad")], capture_output=True)
        allowed = count in (1,1000)
        assert (source.returncode == 0) == allowed
        dest = folder/f"native-{count}"
        native(jar, version, folder, dest, 0, 0, expected=0 if allowed else 2)
        if not allowed:
            assert not (dest/"results").exists()
            assert "between 1 and 1000" in (dest/"WARNINGS.md").read_text()
        outcomes[str(count)] = {"original_accepted":allowed, "native_accepted":allowed,
                                "invalid_returned_actionable_failure":not allowed}
    return outcomes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "controls", "runtime-root", "scratch", "report"):
        parser.add_argument("--"+name, required=True, type=Path)
    a = parser.parse_args()
    work = a.scratch.resolve()
    work.mkdir()
    cases = {"public_pbmc":{}, "encoding_edges":{}}
    for edition in ("1.99.99.3","2.4.0"):
        edge = work/f"edge-{edition}"
        subprocess.run([str(a.runtime_root/edition/"bin/python"), str(Path(__file__).with_name("native_compare.py")),
                        "source-edge", str(edge), edition], check=True)
        for kind, inputs, reference, minimum, tsse in [
                ("public_pbmc",a.controls/"control",a.controls/f"direct-{edition}",500,5),
                ("encoding_edges",edge,edge,0,0)]:
            dest = native(a.jar, edition, inputs, work/f"{kind}-{edition}", minimum, tsse)
            cases[kind][edition] = compare(dest, reference, inputs/"fragments.tsv", edition)
    report = {"status":"passed", "jar_sha256":digest(a.jar), "cases":cases,
              "legacy_bed_score_bounds": legacy_bounds(a.jar,a.runtime_root,work/"score-bounds"),
              "external_sort":study_spill(a.controls/"control",work/"public_pbmc-2.4.0/results",work,a.jar),
              "source": {"1.99.99.3":{"core_commit":"d58c7b637ed9e7b2f6e2c9b193ca1e6db960a72a",
                                     "pypi_sdist_sha256":"3b464e4393a3cba89738b8ec18d8080ca09183855c3b85d53ff16d2a057f72ed"},
                         "2.4.0":{"core_commit":"7154268673e8a50046b67af4fbf2512953a3a42f",
                                  "pypi_sdist_sha256":"54dad58eabc085a7706559938bd6cea7995204f36c138497650ea5f6e2d3291d"}},
              "scope":"Comparison of fragment-QC, paired input-length diagnostics and sparse tile counts. The PBMC source region is a public technical control."}
    a.report.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
