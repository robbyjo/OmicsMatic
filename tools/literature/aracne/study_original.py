"""Run the unmodified academic ARACNe-AP binary on the observational CUMC panel."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from shutil import copyfile
import subprocess

ORIGINAL = "7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(args):
    if sha(args.jar) != ORIGINAL:
        raise ValueError("Unrecognized original JAR")
    panel = args.panel.resolve()
    root = args.output.resolve()
    root.mkdir()
    calibration = root / "calibration"
    calibration.mkdir()
    binary = [str(args.java.resolve()), "-Xms32m", "-Xmx1536m", "-jar", str(args.jar.resolve())]
    common = ["-e", str(panel/"expression.tsv"), "--tfs", str(panel/"regulators.txt"), "--pvalue", "1E-8"]
    def run(where, log, options):
        with (where / log).open("xb") as stream:
            subprocess.run(binary + options, stdout=stream, stderr=subprocess.STDOUT, check=True)
    run(calibration, "original.log", common + ["-o", str(calibration), "--calculateThreshold", "--seed", "1"])
    threshold, = calibration.glob("miThreshold*.txt")
    mi = float(threshold.read_text().strip())
    if not 0 < mi < 2:
        raise ValueError("Unexpected original cutoff")
    def newrun(name):
        directory = root / name
        directory.mkdir()
        copyfile(threshold,directory/threshold.name)
        return directory
    singles = []
    for name in ["dpi","no-dpi"]:
        out = newrun(name)
        flags = ["--nodpi"] if name=="no-dpi" else []
        run(out, "original.log", common + ["-o",str(out),"--seed","1","--threads","1","--nobootstrap"] + flags)
        network, = out.glob("*network.txt")
        singles.append({"mode":name,"network_sha256":sha(network)})
    consensus = newrun("consensus")
    def bootstrap(seed):
        run(consensus, "bootstrap-%03d.log"%seed, common + ["-o",str(consensus),"--seed",str(seed),"--threads","1"])
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(bootstrap,range(1,101)))
    boots = sorted(consensus.glob("bootstrapNetwork*"))
    if len(boots) != 100:
        raise ValueError("Expected 100 distinct original bootstrap files; found "+str(len(boots)))
    run(consensus,"consolidate.log",["-o",str(consensus),"--consolidate"])
    network = consensus / "network.txt"
    if not network.is_file():
        raise ValueError("Original did not produce the consensus")
    result = {"jar_sha256":ORIGINAL,"java_version":subprocess.check_output([binary[0],"-version"],stderr=subprocess.STDOUT,text=True).strip(),
              "expression_sha256":sha(panel/"expression.tsv"),"regulators_sha256":sha(panel/"regulators.txt"),
              "mi_pvalue":1e-8,"calibration_seed":1,"mi_threshold_nats":mi,"threshold_file":threshold.name,
              "threshold_sha256":sha(threshold),"single_networks":singles,"seed_start":1,"seed_end":100,
              "bootstraps":len(boots),"threads_per_process":1,"bootstrap_workers":args.jobs,
              "consolidation":"original default Poisson threshold 0.05 with Bonferroni",
              "consensus_sha256":sha(network)}
    with (root/"ORIGINAL.json").open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("panel","output","jar","java"):
        p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--jobs",type=int,choices=range(1,9),default=4)
    main(p.parse_args())
