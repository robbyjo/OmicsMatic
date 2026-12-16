"""Run the verified hapROH 0.70 male-X hapCon implementation."""
import argparse
import contextlib
import importlib.util
import math
from pathlib import Path
import re
import sys
import traceback


def unavailable(message):
    Path("prerequisite.txt").write_text(message + "\n", encoding="utf8")
    raise SystemExit(3)


def runtime():
    source = Path(__file__).with_name("call_original.py")
    spec = importlib.util.spec_from_file_location("omicsmatic_haproh_probe", source)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    try:
        with Path("runtime.txt").open("w", encoding="utf8") as log, contextlib.redirect_stdout(log):
            return probe.probe()
    except Exception as exc:
        unavailable("Restore the verified hapROH 0.70 Python environment: " + str(exc))


def validate_inputs(a, con, exclude):
    import h5py
    import numpy as np
    import pandas as pd
    import pysam
    meta = pd.read_csv(a.meta, sep="\t", dtype=str)
    if not {"sample", "pop", "super_pop"}.issubset(meta.columns):
        raise ValueError("Metadata requires tab-separated sample, pop and super_pop columns")
    with h5py.File(a.reference, "r") as ref:
        ids = ref["samples"].asstr()[:]
        if meta["sample"].duplicated().any() or not np.array_equal(ids, meta["sample"].values):
            raise ValueError("Reference samples and metadata sample IDs must match exactly in order")
        for name in ["variants/POS","variants/MAP","variants/REF","variants/ALT"]:
            if name not in ref:
                raise ValueError("Missing HDF5 reference dataset " + name)
        positions = ref["variants/POS"][:]
        maps = ref["variants/MAP"][:]
        if len(positions) == 0 or len(maps) != len(positions) or not np.isfinite(maps).all() or \
                np.any(np.diff(positions.astype(np.int64)) <= 0) or np.any(np.diff(maps) < 0):
            raise ValueError("Reference positions must increase and the genetic map must be finite and nondecreasing")
        if not np.any((positions >= 5000000) & (positions <= 154900000)):
            unavailable("No candidate X sites in the source interval from 5,000,000 to 154,900,000 bp")
        gt = "calldata/GTbinary" if a.lowmem else "calldata/GT"
        if gt not in ref or (a.lowmem and "sex" not in meta):
            unavailable("Restore the matching genotype representation (" + gt + ") and sex metadata for low-memory mode")
    known = set(meta["pop"]) | set(meta["super_pop"])
    unknown = (set(con) | set(exclude)) - known
    if unknown:
        raise ValueError("Unknown population labels in reference metadata: " + ",".join(sorted(unknown)))
    if (~(meta["pop"].isin(exclude) | meta["super_pop"].isin(exclude))).sum() == 0:
        unavailable("The exclusion list removes every copying donor")
    if a.bam:
        with pysam.AlignmentFile(a.bam, "rb") as bam:
            if "X" not in bam.references:
                raise ValueError("The original BAM reader requests contig X. For chrX, supply explicit-base X-only mpileup or BamTable")
            if not bam.has_index():
                unavailable("Index the coordinate-sorted BAM with samtools index and supply its adjacent .bai")


def main():
    p = argparse.ArgumentParser()
    for arg in ("reference","meta","iid","contaminants","exclude"):
        p.add_argument("--"+arg,required=True)
    group = p.add_mutually_exclusive_group(required=True)
    for arg in ("bam","mpileup","bamtable"):
        group.add_argument("--"+arg)
    p.add_argument("--initial",type=float,required=True)
    p.add_argument("--jump",type=float,required=True)
    p.add_argument("--miscopy",type=float,required=True)
    p.add_argument("--mapq",type=int,required=True)
    p.add_argument("--baseq",type=int,required=True)
    p.add_argument("--lowmem",action="store_true")
    a = p.parse_args()
    original = runtime()
    con = [] if a.contaminants == "ALL" else ["EUR","EAS","SAS","AMR"] if a.contaminants == "OOA" else a.contaminants.split(",")
    exclude = [] if a.exclude == "NONE" else a.exclude.split(",")
    validate_inputs(a, con, exclude)
    try:
        result = original.hapCon_chrom_BFGS(iid=a.iid, mpileup=a.mpileup, bam=a.bam,
            bamTable=a.bamtable, q=a.mapq, Q=a.baseq, n_ref=2504, diploid_ref=True, exclude_pops=exclude,
            conPop=con, h5_path1000g=a.reference, meta_path_ref=a.meta, folder_out=str(Path.cwd()),
            c=a.initial, roh_jump=a.jump, e_rate_ref=a.miscopy, lowmem=a.lowmem, logfile=False,
            output=False, cleanup=False, prefix="hapCon")
    except Exception as exc:
        import h5py
        import numpy as np
        for converted in Path.cwd().glob("*.hdf5"):
            with h5py.File(converted, "r") as target:
                if "calldata/AD" in target and not np.any(target["calldata/AD"][:] > 0):
                    unavailable("No target X SNPs had reference or alternate reads in the original conversion. Check assembly, chromosome, population panel and depth")
        frames = traceback.extract_tb(exc.__traceback__)
        if isinstance(exc, ZeroDivisionError) and any("major_adj" in (f.line or "") or "major_foc" in (f.line or "") for f in frames):
            unavailable("No informative multiread sites for the original genotyping-error calculation. Inspect coverage or supply X-only mpileup with informative flanks")
        raise
    import h5py
    import numpy as np
    mle, low, high, n = float(result[0]),float(result[1]),float(result[2]),int(result[3])
    if n == 0:
        unavailable("No target SNPs have reference/alternate reads. Check assembly, X contig and panel")
    if not math.isfinite(mle) or not 0 <= mle <= .5:
        raise ValueError("Original optimizer returned an invalid point estimate")
    raw = Path(a.iid + ".hapCon.txt").read_text().splitlines()
    if (len(raw) != 4 or not raw[0].endswith(": "+str(n)) or
            not raw[1].startswith("Method1:") or "genotyping error" not in raw[2]):
        raise ValueError("Original four-line report is missing or inconsistent")
    error = float(raw[2].rsplit(":",1)[1])
    if not math.isfinite(error) or not 0 <= error <= 1:
        raise ValueError("Original report contains an invalid flanking error estimate")
    printed = re.fullmatch(r"\s*MLE for contamination using BFGS:\s*(\S+)\s+\((\S+) - (\S+)\)",raw[3])
    if not printed:
        raise ValueError("Cannot parse original contamination estimate")
    for actual, text in zip((mle,low,high),printed.groups()):
        v=float(text)
        if not (np.isnan(v) and np.isnan(actual)) and not math.isclose(v, actual, abs_tol=5.00001e-7, rel_tol=0):
            raise ValueError("Rounded original report and returned fit disagree")
    h5, = Path.cwd().glob("*.hdf5")
    with h5py.File(h5,"r") as f:
        x = f["calldata/AD"][:,0,:]
        if x.ndim != 2 or x.shape[1] != 2 or np.any(x < 0) or np.count_nonzero(x.sum(axis=1) > 0) != n:
            raise ValueError("Converted allele-depth HDF5 disagrees with the reported target site count")
    if h5.name != "target.hdf5":
        h5.rename("target.hdf5")
    warnings = []
    if not math.isfinite(low) or not math.isfinite(high):
        warnings.append("The original optimizer could not estimate a finite confidence interval. The point estimate is retained; inspect coverage and original.log.")
    elif low > mle or high < mle:
        raise ValueError("Returned confidence interval does not contain its point estimate")
    elif low < 0 or high > .5:
        warnings.append("The source confidence interval extends beyond the optimizer bounds. The interval is retained as returned.")
    if mle == 0 or mle == .5:
        warnings.append("The original MLE is on the optimization boundary. Inspect coverage and the confidence interval.")
    def field(x):
        return str(x) if math.isfinite(x) else "NA"
    with open("estimate.tsv","w",encoding="utf8",newline="\n") as out:
        out.write("iid\tcovered_sites\tflank_error_reported\tcontamination\tlower95\tupper95\n")
        out.write("\t".join([a.iid,str(n),str(error),field(mle),field(low),field(high)])+"\n")
    Path("fit-warnings.txt").write_text("\n".join(warnings),encoding="utf8")


if __name__ == "__main__":
    main()
