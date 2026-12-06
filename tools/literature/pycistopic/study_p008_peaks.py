"""Replay the P008 peak preparation on released fragments and study-annotated cells from one donor."""
import argparse
import contextlib
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, values):
    with path.open("x") as out:
        json.dump(values, out, indent=2, allow_nan=False)
        out.write("\n")


def subset(fragments, selection, out):
    """Preserve source fragment coordinates, order, barcode and read support while selecting notebook groups."""
    out.mkdir(parents=True, exist_ok=False)
    by_barcode, counts, before = {}, {}, {}
    for tissue in ("epithelium", "mesenchyme"):
        source = selection / (tissue + ".tsv")
        before[tissue] = digest(source)
        with source.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        counts[tissue] = {"eligible_cells":len(rows), "fragment_rows":0, "fragment_read_support":0}
        for row in rows:
            barcode = row["barcode"].encode()
            if barcode in by_barcode or not row["HarmonisedClusters"]:
                raise ValueError("Missing cell type or repeated study barcode across tissue sets")
            by_barcode[barcode] = tissue
    seen = set()
    total = 0
    with contextlib.ExitStack() as stack:
        outputs = {name:stack.enter_context(gzip.open(out/(name+".tsv.gz"),"xb",compresslevel=2)) for name in counts}
        with gzip.open(fragments,"rb") as f:
            for line in f:
                if line.startswith(b"#"): continue
                total += 1
                fields = line.rstrip().split(b"\t")
                if len(fields) < 5:
                    raise ValueError("Expected chromosome, start, end, cell barcode and read support")
                key = fields[3]
                if key in by_barcode:
                    t = by_barcode[key]
                    outputs[t].write(line)
                    counts[t]["fragment_rows"] += 1
                    counts[t]["fragment_read_support"] += int(fields[4])
                    seen.add(key)
    missing = set(by_barcode) - seen
    if missing: raise ValueError(f"{len(missing)} selected cell barcodes have no original fragment; check barcode suffixes")
    for tissue in counts:
        counts[tissue]["selection_sha256"] = before[tissue]
        counts[tissue]["fragment_subset_sha256"] = digest(out/(tissue + ".tsv.gz"))
    write_json(out/"selection.json",dict(raw_fragment_sha256=digest(fragments), raw_fragment_rows=total, tissues=counts))


def run(selection, subset_path, references, tissue, out, macs):
    import pandas as pd
    import pyranges as pr
    from scipy.io import mmwrite
    from importlib.metadata import version
    from pycisTopic.pseudobulk_peak_calling import export_pseudobulk, peak_calling
    from pycisTopic.iterative_peak_calling import get_consensus_peaks
    from pycisTopic.cistopic_class import create_cistopic_object_from_fragments
    if version("pycisTopic") != "1.0.2":
        raise ValueError("The P008 original remove_duplicates=True API was qualified with unmodified pycisTopic v1.0.2")
    out.mkdir(parents=True, exist_ok=False)
    anno = pd.read_csv(selection / (tissue + ".tsv"), sep="\t", dtype=str)
    if not anno["barcode"].is_unique or anno["Sample"].nunique() != 1:
        raise ValueError("Expected unique barcodes from one selected donor")
    sample = anno.Sample.iloc[0]
    metadata = anno.copy()
    metadata.index = pd.Index(anno["barcode"] + "___" + anno["Sample"], name="fragment_cell")
    chrom_path = references / "p008.hg38.chrom.sizes"
    blacklist = references / "hg38-blacklist.v2.bed"
    chroms = pd.read_csv(chrom_path, sep="\t", names=["Chromosome", "End"])
    chroms.insert(1,"Start",0)
    genome = pr.PyRanges(chroms)
    fragments = str((subset_path / (tissue+".tsv.gz")).resolve())
    bed_paths, bw_paths = export_pseudobulk(input_data=metadata, variable="HarmonisedClusters", chromsizes=genome,
        bed_path=str(out/"beds"), bigwig_path=str(out/"bigwigs"), path_to_fragments={sample:fragments}, sample_id_col="Sample",
        n_cpu=1, normalize_bigwig=True, remove_duplicates=True, split_pattern="___")
    # The release returns BigWig and fragment dictionaries. Identify the BED outputs by their actual type.
    if not all(".bed" in Path(path).name.lower() for path in bed_paths.values()):
        bed_paths, bw_paths = bw_paths, bed_paths
    if set(bed_paths) != set(anno.HarmonisedClusters) or not all(Path(path).is_file() for path in bed_paths.values()):
        raise ValueError("Pseudobulk group names or BED files differ from the original annotations")
    peaks = peak_calling(macs_path=str(macs), bed_paths=bed_paths, outdir=str(out/"macs"), genome_size="hs",
                         n_cpu=1, input_format="BEDPE", shift=73, ext_size=146, keep_dup="all", q_value=.05, nolambda=True)
    if set(peaks) != set(bed_paths):
        raise ValueError("MACS2 did not return every requested group")
    by_group, macs_files = {}, {}
    with (out/"group-peaks.tsv").open("x") as manifest:
        manifest.write("group\tnarrowpeak\n")
        for group, table in peaks.items():
            by_group[group] = len(table)
            path, = [f for f in (out/"macs").rglob("*.narrowPeak") if f.name == group+"_peaks.narrowPeak"]
            macs_files[group] = digest(path)
            manifest.write(f"{group}\t{path.relative_to(out)}\n")
    consensus = get_consensus_peaks(peaks, 250, genome, str(blacklist))
    table = consensus.df
    if table.empty:
        raise ValueError("No consensus peaks returned")
    bed = out/"consensus.bed"
    table[["Chromosome","Start","End"]].to_csv(bed, header=False, index=False, sep="\t")
    table.to_csv(out/"consensus.tsv", index=False, sep="\t")
    # The notebooks supply QC metadata for the selected barcodes. Input selection is held fixed here.
    # The raw fragment matrix depends on coordinates and the explicit valid barcode set.
    obj = create_cistopic_object_from_fragments(path_to_fragments=fragments, path_to_regions=str(bed),
            path_to_blacklist=str(blacklist), valid_bc=anno.barcode.tolist(), n_cpu=1, project=sample)
    matrix = obj.fragment_matrix.tocsr()
    if matrix.shape != (len(obj.region_names),len(obj.cell_names)) or matrix.shape[1] != len(anno):
        raise ValueError(f"Peak-by-cell matrix or eligible cell membership differs: {matrix.shape} vs {len(anno)}")
    if {b.split("___")[0] for b in obj.cell_names} != set(anno.barcode):
        raise ValueError("Original output cell identities differ")
    mmwrite(out/"matrix.mtx", matrix, symmetry="general")
    (out/"regions.tsv").write_text("\n".join(obj.region_names)+"\n")
    (out/"cells.tsv").write_text("\n".join(obj.cell_names)+"\n")
    report = dict(tissue=tissue, sample=sample, eligible_cells=len(anno), cells_by_group=anno.HarmonisedClusters.value_counts().to_dict(),
                  pycistopic=version("pycisTopic"), macs_version=subprocess.check_output([str(macs),"--version"],text=True).strip(),
                  input_fragment_sha256=digest(Path(fragments)), selection_sha256=digest(selection/(tissue+".tsv")),
                  underlying_groups=len(peaks), narrowpeaks_by_group=by_group, narrowpeak_sha256=macs_files,
                  half_width=250, blacklist_sha256=digest(blacklist), chromsizes_sha256=digest(chrom_path),
                  consensus_peaks=len(table), matrix_dimensions=list(matrix.shape), matrix_nnz=matrix.nnz,
                  matrix_fragment_counts=int(matrix.sum()), bed_sha256=digest(bed), table_sha256=digest(out/"consensus.tsv"),
                  matrix_sha256=digest(out/"matrix.mtx"), region_ids_sha256=digest(out/"regions.tsv"),
                  cell_ids_sha256=digest(out/"cells.tsv"), driver_sha256=digest(Path(__file__)))
    write_json(out/"study-preparation.json",report)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command",required=True)
    split = sub.add_parser("subset")
    for key in ("fragments","selection","out"): split.add_argument("--"+key,type=Path,required=True)
    prepare = sub.add_parser("prepare")
    for key in ("selection","subsets","references","out","macs"): prepare.add_argument("--"+key,type=Path,required=True)
    prepare.add_argument("--tissue",choices=["epithelium","mesenchyme"],required=True)
    a=p.parse_args()
    if a.command=="subset": subset(a.fragments,a.selection,a.out)
    else: run(a.selection,a.subsets,a.references,a.tissue,a.out,a.macs)
