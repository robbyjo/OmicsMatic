"""Compare each supported FastQC binary with its OmicsMatic entry point on the same inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import zipfile
from install_fastqc import ARCHIVE_SHA256

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "src/test/resources"
MAIN = "uk.ac.babraham.FastQC.FastQCApplication"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(command, expected=0):
    result = subprocess.run(list(map(str, command)), capture_output=True, text=True, timeout=240)
    if result.returncode != expected:
        raise RuntimeError(f"Expected exit {expected}, got {result.returncode} from {command}: {result.stdout} {result.stderr}")


def reports(directory):
    output = {}
    for report in directory.glob("*_fastqc.zip"):
        with zipfile.ZipFile(report) as archive:
            def member(suffix):
                name, = [n for n in archive.namelist() if n.endswith("/"+suffix)]
                return archive.read(name).replace(b"\r\n", b"\n")
            data = member("fastqc_data.txt")
            summary = member("summary.txt")
        lines = data.decode().splitlines()
        total = next(int(line.split("\t")[1]) for line in lines if line.startswith("Total Sequences\t"))
        lengths = next(line.split("\t")[1] for line in lines if line.startswith("Sequence length\t"))
        output[report.name] = dict(sequences=total, sequence_length=lengths, modules=len(summary.splitlines()),
            warnings=sum(line.startswith(b"WARN\t") for line in summary.splitlines()),
            failures=sum(line.startswith(b"FAIL\t") for line in summary.splitlines()),
            data_sha256=hashlib.sha256(data).hexdigest(), summary_sha256=hashlib.sha256(summary).hexdigest())
    if not output:
        raise ValueError(f"Missing reports under {directory}")
    return output


def qualify(java, jar, runtimes, directory, release, mode, inputs, counts):
    home = runtimes / release / "FastQC"
    result = directory / release / mode
    direct = result / "direct"
    direct.mkdir(parents=True)
    app = result / "packaged"
    run([java, "-Djava.awt.headless=true", "-Dfastqc.output_dir="+str(direct),
         "-Dfastqc.sequence_format="+mode, "-cp", str(home)+os.pathsep+str(home/"*"), MAIN, *inputs])
    options = ["--reads", inputs[0], "--reads2", inputs[1]] if mode=="fastq" else [
        "--alignment", inputs[0], "--alignment-scope", "mapped" if mode.endswith("_mapped") else "all"]
    run([java,"-jar",jar,"sequence-qc","--method","fastqc","--fastqc-home",home,"--fastqc-version",release,
         *options,"--out",app,"--no-config"])
    original = reports(direct)
    if reports(app) != original or sorted(r["sequences"] for r in original.values()) != sorted(counts):
        raise ValueError(f"Direct or expected counts differed for {result}")
    lengths = {r["sequence_length"] for r in original.values()}
    if mode in {"sam", "sam_mapped"} and lengths != ({"20-28"} if mode == "sam" else {"20"}):
        raise ValueError(f"Soft clipping or population selection differs for {result}")
    return dict(release=release, format=mode, reports=original)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ["java","jar","runtimes","out","public-bam"]:
        parser.add_argument("--"+name, required=True, type=Path)
    args=parser.parse_args()
    root=args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    public=args.public_bam.resolve()
    if digest(public)!="14b3d1815de6f268a4e6708d79e5e8dcfa6929dd05539690bd22841b978e8da1":
        raise ValueError("Public blood BAM differs from the qualified 5,000-record input")
    fixture=FIXTURES/"org/jlinalg/sequence/htseq-native-files"
    sam=root/"clipped.sam"
    # Add a reverse-strand read with asymmetric soft clips and a distinctive quality profile.
    sam.write_bytes((fixture/"single.sam").read_bytes()+b"zclip\t16\tchr1\t501\t60\t5S20M3S\t*\t0\t0\t"+b"ACGT"*7+b"\t"+b"!!!!!"+b"I"*20+b"###\n")
    fastq=[FIXTURES/"kallisto"/name for name in ("read1.fastq.gz","read2.fastq.gz")]
    import gzip
    counts=[len(gzip.decompress(f.read_bytes()).splitlines())//4 for f in fastq]
    cases=[("fastq",fastq,counts),("sam",[sam],[19]),("sam_mapped",[sam],[18]),
           ("bam",[fixture/"single.bam"],[18]),("bam_mapped",[public],[5000])]
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures=[pool.submit(qualify,args.java,args.jar.resolve(),args.runtimes.resolve(),root,ver,mode,inputs,n)
                 for ver in ARCHIVE_SHA256 for mode,inputs,n in cases]
        results=[f.result() for f in futures]
    controls={}
    for case,opts,status in [
        ("wrong-release",["--fastqc-version","0.11.4","--reads",fastq[0]],3),
        ("missing-runtime",["--fastqc-home",root/"missing","--reads",fastq[0]],3),
        ("no-mapped-records",["--alignment",fixture/"header-only.bam","--alignment-scope","mapped"],2),
        ("ambiguous-input",["--alignment",sam,"--alignment-scope","all","--reads",fastq[0]],2)]:
        args_home=[] if case=="missing-runtime" else ["--fastqc-home",args.runtimes/"0.13.0/FastQC"]
        dest=root/case
        run([args.java,"-jar",args.jar,"sequence-qc","--method","fastqc",*args_home,*opts,"--out",dest,"--no-config"],status)
        if (dest/"results.tsv").exists() or not (dest/"WARNINGS.md").is_file():
            raise ValueError(f"Missing error or published partial results: {case}")
        controls[case]=status
    qualification=dict(comparisons=results,controls=controls,archive_sha256=ARCHIVE_SHA256,
        public_bam_sha256=digest(public),jar_sha256=digest(args.jar),
        source_sha256_lf={str(p.relative_to(ROOT).as_posix()):hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
        for p in [Path(__file__).resolve(),ROOT/"tools/literature/install_fastqc.py",*[ROOT/"src/main/java/org/jlinalg/cli"/(n+".java") for n in ["SequenceToolsCli","FastqcInput","NativeQcReports"]]]})
    (root/"qualification.json").write_text(json.dumps(qualification,indent=2)+"\n",encoding="utf8")
    print(f"{len(results)} direct comparisons and {len(controls)} failure controls passed")


if __name__ == "__main__":
    main()
