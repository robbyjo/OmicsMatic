"""Run the unmodified MAPS preparation, regression, and formatting commands on the author example."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

SET = "test_set1.10k"


def run(command, log):
    with log.open("xb") as f:
        result = subprocess.run([str(x) for x in command], stdout=f, stderr=subprocess.STDOUT)
    return result.returncode


def prepare(refs, out, python):
    inp = refs / "input"
    src = refs / "source" / "MAPS.py"
    template = (refs / "published" / "maps_test_set1.maps").read_text()
    params = dict(line.split("=", 1) for line in template.splitlines())
    params.update(OUT_DIR=str(out)+"/", MACS2_PATH=str(inp / "peaks.narrowPeak"), GF_PATH=str(inp / "features.tsv"),
                  LONG_PATH=str(inp / "contacts")+"/", SHORT_PATH=str(inp / "contacts")+"/")
    out.mkdir()
    config = out / "direct.maps"
    config.write_text("".join(k+"="+v+"\n" for k,v in params.items()))
    return run([python, src, config], out / "prepare.log")


def fit(refs, out, rscript, model, chroms, filter_mode=False):
    out.mkdir()
    for p in (refs / "published").glob("reg_raw.*"):
        if p.suffix in (".and", ".xor"):
            shutil.copyfile(p, out / p.name)
    opts = ["None", model]
    if filter_mode:
        # One observed chr1 coordinate, selected from the original input.
        label = (refs / "published" / "reg_raw.chr1.test_set1.10k.and").read_text().splitlines()[1].split("\t")[1]
        f = out / "filter.tsv"
        f.write_text("chr\tbin\nchr1\t"+label+"\n")
        opts = [str(f)]  # the original caller applies this file only in the five-argument invocation
    rc = run([rscript, refs/"source"/"MAPS_regression_and_peak_caller.r", str(out)+"/", SET, "10000", chroms, *opts], out / "fit.log")
    if not rc and (out / (SET+".2.peaks")).is_file():
        return run([rscript, refs/"source"/"MAPS_peak_formatting.r", str(out)+"/", SET, "2", "10000"], out / "format.log")
    return rc or 2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--python", required=True)
    p.add_argument("--rscript", default="Rscript")
    args=p.parse_args()
    refs=args.refs.resolve()
    out=args.work.resolve()
    out.mkdir()
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {"prepare": pool.submit(prepare, refs, out/"prepare", args.python)}
        tests = [
            ("pospoisson", "pospoisson", "19X", False),
            ("negbinom", "negbinom", "19X", False),
            ("filtered", "pospoisson", "19X", True),
            ("negbinom-chr1-5", "negbinom", "5", False),
            ("filtered-autosomes", "pospoisson", "19", True),
        ]
        for name, model, chroms, f in tests:
            jobs[name] = pool.submit(fit, refs, out/name, args.rscript, model, chroms, f)
        codes={k:v.result() for k,v in jobs.items()}
    print(codes)
    expected={"prepare":0,"pospoisson":0,"negbinom":1,"filtered":1,"negbinom-chr1-5":0,"filtered-autosomes":0}
    if codes != expected:
        raise SystemExit(2)
    for name, diagnostic in [("negbinom", "theta.ml"), ("filtered", "'file' must be a character string or connection")]:
        if diagnostic not in (out/name/"fit.log").read_text():
            raise ValueError("Unexpected upstream diagnostic for " + name)


if __name__ == "__main__":
    main()
