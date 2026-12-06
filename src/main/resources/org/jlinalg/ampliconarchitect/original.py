"""OmicsMatic client for the installed, unmodified human tumor reconstruction runtime."""
import csv
import hashlib
import importlib
from importlib import metadata
import json
import logging
import math
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys

class MissingInput(Exception):
    pass

def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()

def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")

def require_file(path):
    if not path.is_file():
        raise MissingInput(f"Supply the required file {path}")
    return path

def verify_source(root, spec, standalone):
    src = root / "src" if (root / "src").is_dir() else root
    names = ["clarabel_solver.py"] if standalone else list(spec["files"])
    for name in names:
        if sha(require_file(src / name)) != spec["files"][name]:
            raise ValueError(f"{name} differs from the supported AmpliconArchitect {spec['version']} release")
    sys.path.insert(0, str(src))
    return src

def references(opt, work):
    assembly = opt["reference"]
    root = Path(opt["data-repo"])
    ref = root / assembly
    mapping = require_file(ref / "file_list.txt")
    files = {mapping}
    keys = {}
    for line in mapping.read_text().splitlines():
        words = line.split()
        if not words or words[0].startswith("#"):
            continue
        if len(words) < 2 or words[0] in keys:
            raise ValueError(f"Invalid AA reference mapping: {line}")
        keys[words[0]] = words[1]
    # The published GRCh38 bundle declares exon_file as '#unused'.
    for key in ("fa_file", "chrLen_file", "oncogene_filename", "centromere_filename",
                "mapability_exclude_filename", "conserved_regions_filename", "segdup_filename",
                "duke35_filename", "gene_filename", "exon_file"):
        value = keys.get(key)
        if not value or value.startswith("#"):
            if key in ("fa_file", "chrLen_file"):
                raise MissingInput(f"Restore the AA {assembly} reference key {key}")
            if key != "exon_file":
                warn(f"The selected reference has no {key}. Check the annotation bundle for {assembly}.")
            continue
        if Path(value).is_absolute() or ".." in Path(value).parts:
            raise ValueError(f"Expected a path within the AA assembly directory at {key}")
        files.add(require_file(ref / value))
    fasta = ref / keys["fa_file"]
    files.add(require_file(Path(str(fasta) + ".fai")))
    if (Path(str(fasta) + ".gzi")).is_file():
        files.add(Path(str(fasta) + ".gzi"))
    if "coverage-stats" in opt or historical:
        root = work / "repository"
        root.mkdir()
        (root / assembly).symlink_to(ref, target_is_directory=True)
        if "coverage-stats" in opt:
            shutil.copyfile(opt["coverage-stats"], root / "coverage.stats")
    os.environ["AA_DATA_REPO"] = str(root)
    return fasta, files

def check_alignment(path, reference, files):
    import pysam
    p = Path(path)
    with pysam.AlignmentFile(str(p), "rc" if p.suffix == ".cram" else "rb", reference_filename=str(reference)) as bam:
        if not bam.has_index():
            raise MissingInput(f"Index the coordinate-sorted alignment {p}")
        if bam.header.to_dict().get("HD", {}).get("SO") not in ("coordinate", None):
            raise ValueError(f"Expected coordinate-sorted alignment {p}")
        for suffix in (".bai", ".crai", ".csi"):
            for idx in (Path(str(p) + suffix), p.with_suffix(suffix)):
                if idx.is_file():
                    files.add(idx)
        return dict(zip(bam.references, bam.lengths))

def check_seeds(path, sequence_lengths, reference):
    import pysam
    with pysam.FastaFile(str(reference)) as fasta, open(path, encoding="utf-8") as seeds:
        sizes = dict(zip(fasta.references, fasta.lengths))
        count = 0
        for line in seeds:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            f = line.split()
            if len(f) < 3:
                raise ValueError("Seed BED requires chromosome, start and end")
            chrom, left, right = f[0], int(f[1]), int(f[2])
            if chrom not in sequence_lengths or sizes.get(chrom) != sequence_lengths[chrom]:
                raise ValueError(f"Seed chromosome {chrom} is absent or has different BAM and FASTA lengths")
            if left < 0 or right < left or right > sizes[chrom]:
                raise ValueError(f"Seed interval outside {chrom}: {left}, {right}")
            count += 1
        if not count:
            raise ValueError("The seed BED contains no intervals")

def table(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def warn(message):
    if message not in notices:
        notices.append(message)

class SolverMessages(logging.Handler):
    def __init__(self):
        super().__init__(logging.WARNING)
        self.messages = []
    def emit(self, record):
        self.messages.append(record.getMessage())

def install_observer(dest):
    import clarabel_solver
    original = clarabel_solver.call_clarabel
    invocations = []
    def observed(n, m, cols, vals, cost, coeff_f):
        weights = [-float(w) for w in coeff_f]
        labels = [f"S{i+1}" for i in range(n)] + [f"J{i+1}" for i in range(m)]
        if len(labels) != len(cost) or len(cols) != 2*n or len(vals) != len(cols):
            raise ValueError("Unexpected original copy-number model dimensions")
        prefix = f"flow-{len(invocations)+1}"
        table(dest / (prefix+"-edges.tsv"), ("edge", "c", "observed"), zip(labels, cost, weights))
        table(dest / (prefix+"-balance.tsv"), ("constraint", "edge", "coefficient"),
              ((f"R{r+1}", labels[j], v) for r in range(len(cols)) for j, v in zip(cols[r], vals[r])))
        monitor = SolverMessages()
        logging.getLogger().addHandler(monitor)
        try:
            x = original(n, m, cols, vals, cost, coeff_f)
        finally:
            logging.getLogger().removeHandler(monitor)
        for message in monitor.messages:
            if "after all retry attempts" in message or "will not be reliable" in message:
                raise ValueError("Original Clarabel failed and returned fallback coefficients. Inspect the solver log and model.")
            warn(message)
        xlist = [float(v) for v in x]
        if len(xlist) != len(cost) or any(not math.isfinite(v) or v < -1e-7 for v in xlist):
            raise ValueError("Nonfinite or negative original copy-number estimates")
        residual = max(abs(sum(xlist[j]*v for j,v in zip(row,values))) for row,values in zip(cols,vals))
        if residual > 1e-5 * max(1., max(map(abs,xlist))):
            raise ValueError("Original copy-number solution exceeds the upstream flow tolerance")
        table(dest / (prefix+"-copies.tsv"), ("edge", "copy_number"), zip(labels, xlist))
        invocations.append(dict(segments=n, junctions=m, maximum_flow_residual=residual))
        return x
    clarabel_solver.call_clarabel = observed
    return invocations

def legacy_runtime(opt):
    name = opt.get("legacy-python", "python2.7")
    interpreter = shutil.which(name)
    if not interpreter:
        raise MissingInput(f"Install Python 2.7, its AmpliconArchitect dependencies and licensed MOSEK 8, then supply --legacy-python ({name})")
    probe = subprocess.run([interpreter, "-B", "-c",
        "import sys; assert sys.version_info[:2] == (2,7); import pysam,numpy,matplotlib,mosek; assert mosek.Env.getversion()[0] == 8; print(mosek.Env.getversion())"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if probe.returncode:
        raise MissingInput("The original 1.2 release needs Python 2.7, pysam, numpy, matplotlib and MOSEK 8 bindings in --legacy-python")
    write_json(stage / "legacy-runtime.json", dict(python=interpreter, mosek=probe.stdout.decode().strip()))
    return interpreter

def reconstruct(opt, src, work, dest):
    fasta, files = references(opt, work)
    lengths = check_alignment(opt["bam"], fasta, files)
    if "coverage-bam" in opt:
        check_alignment(opt["coverage-bam"], fasta, files)
    check_seeds(opt["seeds"], lengths, fasta)
    hashes = {str(p): sha(p) for p in files}
    write_json(stage / "reference-inputs.json", hashes)
    mode = opt.get("mode", "FULL")
    argv = [str(src / "AmpliconArchitect.py"), "--bam", opt["bam"], "--bed", opt["seeds"],
            "--out", str(dest / "aa"), "--ref", opt["reference"], "--runmode", mode,
            "--extendmode", opt.get("extend", "EXPLORE")]
    names = {"coverage-bam":"--cbam", "coverage-bed":"--cbed", "sv-vcf":"--sv_vcf",
             "pair-support":"--pair_support_min", "foldback-support":"--foldback_pair_support_min",
             "downsample":"--downsample", "insert-sdevs":"--insert_sdevs", "max-seed-length":"--max_seed_len",
             "plot-style":"--plotstyle"}
    for key, flag in names.items():
        if key in opt:
            argv.extend([flag, opt[key]])
    if not historical:
        argv.extend(["--solver","clarabel"])
        if "coverage-stats" not in opt:
            argv.append("--no_cstats")
    for key, flag in (("sv-all-filters","--sv_vcf_no_filter"),("sv-single-ended","--sv_vcf_include_sr")):
        if opt.get(key) == "true":
            argv.append(flag)
    write_json(stage / "upstream-arguments.json", argv)
    sys.argv = argv
    try:
        if historical:
            with (stage / "legacy.log").open("w") as log:
                attempt = subprocess.run([legacy, "-B"] + argv, stdout=log, stderr=subprocess.STDOUT)
            if attempt.returncode:
                with (stage / "legacy.log").open(errors="replace") as log:
                    license_error = any("license" in line.lower() and ("error" in line.lower() or "res_err" in line.lower()) for line in log)
                if license_error:
                    raise MissingInput("Configure a licensed MOSEK 8 installation for the selected Python 2.7 interpreter. See legacy.log")
                raise ValueError(f"Original release 1.2 exited {attempt.returncode}. See legacy.log")
        else:
            runpy.run_path(argv[0], run_name="__main__")
    finally:
        logging.shutdown()
        if (dest / "aa.log").is_file():
            shutil.copyfile(dest / "aa.log", stage / "original.log")
    if any(sha(p) != digest for p, digest in hashes.items()):
        raise ValueError("A reference or alignment index changed during reconstruction")
    summary = (dest / "aa_summary.txt").read_text()
    totals = re.findall(r"^#Amplicons = (\d+)\s*$", summary, re.M)
    if len(totals) != 1:
        raise ValueError("Missing the original per-run amplicon count")
    n = int(totals[0])
    if n == 0:
        warn("The original workflow returned zero amplicons. Check the seed intervals and assembly.")
    for i in range(1,n+1):
        name = f"aa_amplicon{i}"
        if mode != "SVVIEW":
            with (dest / (name+"_graph.txt")).open() as graph:
                if not any(l.startswith("sequence\t") for l in graph):
                    raise ValueError(f"{name} has no fitted sequence edge")
        if mode in ("FULL","CYCLES"):
            with (dest / (name+"_cycles.txt")).open() as cycles:
                if not any(l.startswith("Cycle=") for l in cycles):
                    warn(f"{name} contains no reconstructed cycle or path. Inspect the original graph.")
        if mode in ("FULL","SVVIEW"):
            for ext in (".pdf",".png"):
                if not (dest / (name+ext)).stat().st_size:
                    raise ValueError(f"Missing {name}{ext} output")
    if n and mode != "SVVIEW" and not historical and not calls:
        raise ValueError("Found amplicons but no original copy-number fit was observed")
    if dest.joinpath("aa.log").exists():
        for line in dest.joinpath("aa.log").read_text(errors="replace").splitlines():
            if "WARNING:root:" in line or "ERROR:root:" in line:
                warn(line.split(":root:", 1)[-1])
    return n

operation, payload, product_path, stage_path, worker_path = sys.argv[1:]
stage, dest, work = Path(stage_path), Path(product_path), Path(worker_path)
opt = json.loads(Path(payload).read_text())
historical = opt.get("release") == "1.2"
spec = json.loads((work / ("release12.json" if historical else "release.json")).read_text())
notices = []
try:
    standalone = operation == "fit-flow-original"
    src = verify_source(Path(opt["source"]), spec, standalone)
    packages = ["clarabel","numpy","scipy"] if standalone else ["clarabel","numpy","scipy","pysam","matplotlib"]
    if historical:
        packages = ["pysam"]
        legacy = legacy_runtime(opt)
    for name in packages:
        importlib.import_module(name)
    write_json(stage / "runtime.json", dict(upstream_version=spec["version"], commit=spec["commit"],
               python=sys.version, packages={name:metadata.version(name) for name in packages}))
    calls = [] if historical else install_observer(dest)
    if standalone:
        import clarabel_solver
        model = opt["model"]
        n = model["segments"]
        clarabel_solver.call_clarabel(n,len(model["cost"])-n,model["columns"],model["values"],
                                     model["cost"],[-w for w in model["observed"]])
        (dest / "flow-1-copies.tsv").replace(dest / "copies.tsv")
        amplicons = None
    else:
        amplicons = reconstruct(opt,src,work,dest)
    write_json(dest / "original-result.json", dict(amplicons=amplicons, solver="MOSEK 8" if historical else "Clarabel", fits=calls))
    if notices:
        (stage / "upstream-warnings.txt").write_text("\n".join(notices)+"\n")
except (MissingInput, ModuleNotFoundError, metadata.PackageNotFoundError) as exc:
    (stage / "runtime-error.txt").write_text(str(exc))
    sys.exit(3)
except Exception as exc:
    (stage / "runtime-error.txt").write_text(str(exc))
    raise
