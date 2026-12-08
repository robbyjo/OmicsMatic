"""Run the published OpenCRAVAT annotation command against pre-existing public allele tables."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess

def run(source, output, runtime, assembly, official=False, original_format=False):
    output.mkdir(mode=0o700)
    if official:
        with source.open(newline="") as stream:
            rows = [r for r in csv.reader(stream, delimiter="\t") if len(r) >= 7 and not r[0].startswith("#")]
            keys = dict.fromkeys((r[0], r[1], r[3], r[4]) for r in rows)
    else:
        with source.open(newline="") as stream:
            keys = dict.fromkeys((r["chrom"], r["pos"], r["ref"], r["alt"]) for r in csv.DictReader(stream, delimiter="\t"))
    with (output / "input.vcf").open("w") as out:
        out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i, (chrom, pos, ref, alt) in enumerate(keys, 1):
            if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in "ACGT" or alt not in "ACGT":
                continue
            normalized = "chr" + chrom.removeprefix("chr")
            if normalized == "chrMT":
                normalized = "chrM"
            out.write(f"{normalized}\t{pos}\tV{i}\t{ref}\t{alt}\t.\t.\t.\n")
    if not keys:
        raise ValueError("Empty public input")
    config = output / "local-system.json"
    (output / "usage-local").mkdir()
    config.write_text(json.dumps(dict(work_dir=str(output), store_url="disabled://local-only", publish_url="disabled://local-only", modules_dir=str(runtime / "modules"), save_metrics=False,
        metrics_url="disabled://local-only", metrics_dir=str(output / "usage-local"))))
    env = dict(os.environ, OPENCRAVAT_MD=str(runtime / "modules"), OPENCRAVAT_SYSTEM_CONF_PATH=str(config))
    cmd = [str(runtime / "bin/oc"), "run", str(source if original_format else output / "input.vcf"), "--md", str(runtime / "modules"),
           "-m", "hg38", "-a", "vest", "-l", assembly, "--endat", "aggregator", "--mp", "1",
           "--keep-status", "-n", "result", "-d", str(output)]
    with (output / "console.log").open("w") as out:
        subprocess.run(cmd, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
    status = json.loads((output / "result.status.json").read_text())
    if status["status"] != "Finished":
        raise ValueError("Incomplete original analysis")
    print(f"Input contains {len(keys)} distinct allele keys; source reports {status['num_input_var']} input and {status['num_error_input']} errors.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("runtime", type=Path)
    parser.add_argument("assembly", choices=["hg19", "hg38"])
    parser.add_argument("--official-input", action="store_true")
    parser.add_argument("--original-format", action="store_true", help="Run the unchanged original CRAVAT example file; use with --official-input")
    args = parser.parse_args()
    run(args.input.resolve(), args.output.resolve(), args.runtime.resolve(), args.assembly, args.official_input, args.original_format)
