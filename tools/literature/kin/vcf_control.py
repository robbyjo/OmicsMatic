"""Original versus packaged KINgaroo VCF divergence, using the separate designed BAM fixture."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, obj):
    with path.open("x", encoding="utf-8") as output:
        json.dump(obj, output, indent=2)
        output.write("\n")


def check(value, message):
    if not value:
        raise ValueError(message)


def run(cmd, cwd, log, env, expected=0):
    with log.open("x") as output:
        p = subprocess.run(cmd, cwd=cwd, env=env, stdout=output, stderr=subprocess.STDOUT)
    check(p.returncode == expected, "{} returned {}. See {}".format(cmd[0], p.returncode, log))


def original(args, env):
    root = args.out
    root.mkdir(mode=0o700)
    inputs = root / "inputs"
    bams = inputs / "bams"
    bams.mkdir(parents=True)
    for name in ("panel.bed", "targets.txt", "contamination.tsv"):
        shutil.copyfile(args.fixture / name, inputs / name)
    for name in (inputs / "targets.txt").read_text().splitlines():
        for suffix in (".bam", ".bam.bai"):
            shutil.copyfile(args.fixture / "bams" / (name+suffix), bams / (name+suffix))
    (bams / "UNREQUESTED.bam").write_bytes(b"intentionally unselected input")
    vcf = inputs / "panel.vcf"
    count = 0
    with vcf.open("x") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=1,length=26000000>\n##contig=<ID=2,length=26000000>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPopulation\tContaminant\n")
        for row in csv.reader((inputs / "panel.bed").read_text().splitlines(), delimiter="\t"):
            ch, start, end, ref, alt = row
            gt = "1/1" if count % 4 == 0 else "0/0"
            f.write(f"{ch}\t{int(start)+1}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/0\t{gt}\n")
            count += 1
    subprocess.run(["bgzip", "-k", vcf], check=True, env=env)
    subprocess.run(["tabix", "-p", "vcf", str(vcf)+".gz"], check=True, env=env)
    write_json(root / "input-hashes.json", {str(p.relative_to(inputs)):sha(p) for p in inputs.rglob("*") if p.is_file()})
    for variant in ("vcf","fixed"):
        d = root / ("original-" + variant)
        d.mkdir()
        opts = ["-bam","../inputs/bams","-bed","../inputs/panel.bed","-T","../inputs/targets.txt",
                "-cest","../inputs/contamination.tsv","-N","2","-i","1000000","-t","10","-c","2","-s","0","-r","0"]
        if variant == "vcf":
            opts += ["-cnt","1","-d","../inputs/panel.vcf.gz","-tar","Population","-cont","Contaminant"]
        else:
            # Pinned nhFile() flattens the two diploid alleles. For all-zero targets and
            # both contaminant alleles equal to 1 at one quarter of sites, its result is 1/8.
            check(count % 4 == 0, "Designed site count is not a multiple of four")
            opts += ["-cnt","0.125"]
        run([args.python,"-B","-m","KINgaroo",*opts], d, root / ("original-"+variant+".log"), env)
    for matrix in matrices():
        check(sha(root / "original-vcf" / matrix) == sha(root / "original-fixed" / matrix), "Original divergence mismatch: "+matrix)


def matrices():
    return ["input_diffs_hmm.csv", "input_total_hmm.csv", "input_hbd_hmm_diffs.csv", "input_hbd_hmm_total.csv"]


def inventory(root):
    return sorted(x.relative_to(root) for x in root.rglob("*") if x.is_file())


def equivalent(a, b, env):
    if sha(a) == sha(b):
        return "bytes"
    if a.suffix == ".vcf":
        get = lambda p: [line for line in p.read_bytes().splitlines() if not line.startswith(b"##bcftools_viewCommand=")]
        check(get(a)==get(b), "VCF genotype or header mismatch: "+a.name)
        return "all records and headers except bcftools command provenance"
    if a.suffix in (".bam", ".bai"):
        if a.suffix == ".bai":
            x, y = Path(str(a)[:-4]), Path(str(b)[:-4])
            cmd = ["samtools","idxstats"]
        else:
            x, y = a, b
            cmd = ["samtools","view","-h","--no-PG"]
        xf = subprocess.check_output([*cmd,x],env=env).splitlines()
        yf = subprocess.check_output([*cmd,y],env=env).splitlines()
        check([s for s in xf if not s.startswith(b"@PG\t")] == [s for s in yf if not s.startswith(b"@PG\t")],
              "BAM/index scientific mismatch: "+a.name)
        return "complete records and non-program headers or indexed contig counts"
    raise ValueError("Different original and packaged output: "+str(a))


def packaged(args, env):
    root, d = args.out, args.out/"inputs"
    check(args.jar and args.jar_sha256 and sha(args.jar)==args.jar_sha256,"Missing or wrong project JAR")
    # Pass the same inputs through a path with spaces. Upstream's internal samtools .split()
    # works because the adapter isolates its names and passes simple relative paths.
    alias = root / "source inputs"
    alias.symlink_to(d, target_is_directory=True)
    output = root / "packaged"
    cli = [args.java,"-jar",args.jar,"kin","prepare","--bam-dir",alias/"bams","--bed",alias/"panel.bed",
           "--targets",alias/"targets.txt","--estimates",alias/"contamination.tsv","--contamination","1",
           "--divergence-vcf",alias/"panel.vcf.gz","--target-id","Population","--contaminant-id","Contaminant",
           "--chromosomes","2","--interval","1000000","--threshold","10","--cores","2","--sort-index","0",
           "--roh","0","--python",args.python,"--out",output]
    run(cli,root,root/"packaged.log",env)
    direct, actual = root/"original-vcf", output/"results"
    files=inventory(direct)
    check(files == inventory(actual),"Original and packaged product inventories differ")
    checks = {}
    for path in files:
        mode = equivalent(direct/path,actual/path,env)
        checks[mode]=checks.get(mode,0)+1
    before=json.loads((root/"input-hashes.json").read_text())
    check(before=={str(p.relative_to(d)):sha(p) for p in d.rglob("*") if p.is_file()},"Input BAM, VCF, indexes or other input changed")
    inputs=json.loads((output/"input-sha256.json").read_text())
    check(len(inputs)==17 and all("UNREQUESTED" not in json.dumps(x) for x in inputs.values()), "Unexpected consumed input set")
    corrected={x:{"bytes":(actual/x).stat().st_size,"sha256":sha(actual/x)} for x in matrices()}
    # Retrying an existing output must not change the scientific tables or the manifest.
    manifest=sha(output/"manifest.yaml"); run(cli,root,root/"retry.log",env,expected=2)
    check(sha(output/"manifest.yaml")==manifest,"Existing output changed")
    noindex=root/"missing index";noindex.mkdir()
    (noindex/"panel.vcf.gz").symlink_to(d/"panel.vcf.gz")
    retry=list(cli);retry[retry.index("--divergence-vcf")+1]=noindex/"panel.vcf.gz";retry[-1]=root/"missing-index"
    run(retry,root,root/"missing-index.log",env,expected=3)
    check("index" in (root/"missing-index"/"WARNINGS.md").read_text().lower() and not (root/"missing-index"/"results").exists(),
          "Missing-index diagnostic/failure scope is wrong")
    write_json(root/"VCF-CONTROL.json",dict(schema_version=1,status="PASS",producer_sha256=args.jar_sha256,
               source_commit="730066c8d5da174692c5fc66b7a276147e3a705f",verifier_sha256=sha(Path(__file__)),
               fixture="Six designed libraries and two numbered chromosomes, with no study participants.",
               variant_sites=sum(1 for _ in (d/"panel.bed").open()),diploid_design="Target 0/0 throughout; contaminant 1/1 at every fourth SNP and 0/0 otherwise.",
               original_divergence=0.125,divergence_basis="All four corrected matrices from original VCF correction are byte-identical to the independent original KINgaroo run with fixed 0.125, as implied by the release's nhFile() expression.",
               upstream_and_packaged_outputs=len(files),output_checks=checks,corrected_matrices=corrected,
               input_sha256=before,consumed_file_count=len(inputs),unselected_bam_untouched=True,unchanged_inputs=True,
               no_clobber_exit=2,missing_vcf_index_exit=3))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["original","packaged"])
    for k in ("out","fixture","python"):
        p.add_argument("--"+k,type=lambda s:Path(s).absolute(),required=True)
    p.add_argument("--jar",type=lambda s:Path(s).absolute())
    p.add_argument("--jar-sha256");p.add_argument("--java",default=shutil.which("java"))
    args=p.parse_args()
    env=dict(os.environ,PATH=str(args.python.parent)+os.pathsep+os.environ["PATH"],
             OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONHASHSEED="0")
    if args.stage=="original": original(args,env)
    else: packaged(args,env)


if __name__=="__main__":
    main()
