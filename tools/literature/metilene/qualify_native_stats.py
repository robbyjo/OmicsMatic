"""Qualify complete-case metilene statistics against a supplied upstream executable."""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
from compare_native_calls import comparison

def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()

def run(command, log, stdout=None):
    with log.open("xb") as err:
        if stdout:
            with stdout.open("xb") as raw:
                subprocess.run(command, stdout=raw, stderr=err, check=True)
        else:
            subprocess.run(command, stdout=err, stderr=subprocess.STDOUT, check=True)

def check(args):
    matrix, bed = args.matrix.resolve(), args.bed.resolve()
    result = {"matrix_sha256": sha(matrix), "bed_sha256": sha(bed),
              "jar_sha256": sha(args.jar), "binary_sha256": sha(args.binary), "comparisons": {}}
    for method, mode in [("region-stats",2),("cpg-stats",3)]:
        for correction, number in [("bonferroni",1),("bh",2)]:
            label = f"{method}-{correction}"
            prefix = args.out/label
            raw = prefix.with_suffix(".original.tsv")
            region_opts = ["-B",str(bed)] if mode == 2 else []
            direct = [str(args.binary), "-t","1","-f",str(mode),"-a",args.group_a,"-b",args.group_b,
                      "-d","0","-c",str(number), *region_opts, str(matrix)]
            run(direct, prefix.with_suffix(".original.log"), raw)
            native = ["java","-Xmx2g","-jar",str(args.jar),"metilene",method,"--matrix",str(matrix),
                      "--group-a",args.group_a,"--group-b",args.group_b,"--min-diff","0","--adjust",correction,
                      "--out",str(prefix)]
            if mode == 2:
                native.extend(["--regions",str(bed)])
            run(native, prefix.with_suffix(".native.log"))
            item = comparison(raw,prefix/"calls.tsv")
            item["original_sha256"] = sha(raw)
            item["native_sha256"] = sha(prefix/"calls.tsv")
            result["comparisons"][label] = item
            print(label,item["direct_rows"],item["native_rows"],item["shared"],
                  {k:v["mismatch"] for k,v in item["fields"].items()},flush=True)
    with (args.out/"comparison.json").open("x") as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write("\n")
    return any(c["direct_only"] or c["native_only"] or c["first_differences"]
               for c in result["comparisons"].values())

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("matrix","bed","jar","binary","out"):
        p.add_argument("--"+name,required=True,type=Path)
    for name in ("group-a","group-b"):
        p.add_argument("--"+name,required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    raise SystemExit(int(check(args)))
