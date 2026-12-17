"""Offline comparison of table-tools against R and public statistical tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def sources():
    base = "https://raw.githubusercontent.com/"
    p153 = base+"anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/"
    r043 = base+"andersonlab/IBDVerse-sc-eQTL-code/da2d09ca13e3c468807719877d899327518b0522/"
    r019 = base+"kbolton-lab/PARPCarbo_CH/a2023efc2d0cf73ba67271f7b58673febd577997/"
    return {
        "P153.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/41588_2026_2695_MOESM3_ESM.xlsx",
                       "95cffd0f74d8e3f2ae431879b34b5c623fa31de73e4fac54f6a0094a89c199d2"),
        "plot_stats_across_cell_types.R": (p153+"5.Prediction_Properties/plot_stats_across_cell_types.R",
                       "269b51dd3512a5b86420810d0540451368466ffac630f34037cbe3883cd52079"),
        "helper_functions.R": (r043+"qtl_plot/helper_functions.R",
                       "b73230f82782c837843fe19d176d238bfc8e28a8c74e8ed2a676be0eb904d1fd"),
        "read_colocs.R": (r043+"qtl_plot/read_colocs.R",
                       "e5248b356df31eed3597280e0541781bce3116bc3ae2dacda6ef1b09eea952ae"),
        "PARPiCarbo_CH.Rmd": (r019+"PARPiCarbo_CH.Rmd",
                       "41501aa6a64e2e14ef70379bc8f4e533cf8230a8c672cc2ae0061900d41c99a6"),
        "CD_regions.txt": (r043+"data/CD_regions.txt",
                       "5ddfc68096e08636611bd1eb29b7d3c471c9c52a46b5b1ac28e3414f26fdfc83"),
        "IBD_regions.txt": (r043+"data/IBD_regions.txt",
                       "e473d52ba63f8d93490919a73ae1890c646887281b6228e47514793bfd924e7e"),
        "UC_regions.txt": (r043+"data/UC_regions.txt",
                       "90461efabde9a31cd6e66001085031d6506503c414272379f5f2e3fb1728c69c"),
    }


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixtures(d):
    write(d/"a.tsv", "group label value", [("u","01","A"),("u","01","B"),
          ("v","02","C"),("w","03","D"),("w","NA","E")])
    write(d/"b.tsv", "group code value", [("w","NA","F"),("u","01","G"),
          ("z","01","H"),("u","01","I"),("x","04","J"),("v","02","K")])
    write(d/"freq.tsv", "category proportion_class frequency n",
          [("one","first",".25",1), ("two","first",".75",3), ("one","second","1",5)])
    write(d/"numbers.tsv", "id a b c d", [("x",2,3,4,9),("y","NA",-1,3,"NA"),
          ("z",0,"NA","NA","NA"),("empty","NA","NA","NA","NA")])
    write(d/"repeated.tsv", "id name value", [("u","p",1),("v","q",5),("u","p",2),
          ("v","p","NA"),("v","p",6)])
    (d/"serial.csv").write_text('chrom,type,code\n01,"a,b",007\n02,c,008\n', encoding="utf8")


def check(file, reference, numeric):
    with file.open(encoding="utf8", newline="") as f, reference.open(encoding="utf8", newline="") as g:
        a, b = (csv.reader(stream, delimiter="\t") for stream in (f, g))
        header, wanted = next(a), next(b)
        require(header == wanted and len(set(header)) == len(header), (reference.name, header, wanted))
        worst = 0.0
        rows = 0
        for rows, (x, y) in enumerate(zip(a, b, strict=True), 1):
            for k, u, v in zip(header, x, y, strict=True):
                if k in numeric and u != "NA" and v != "NA":
                    diff = abs(float(u)-float(v))/max(1.0, abs(float(v)))
                    require(math.isfinite(diff) and diff <= 1e-11, (reference.name, rows, k, u, v))
                    worst = max(diff, worst)
                else:
                    require(u == v, (reference.name, rows, k, u, v))
    return dict(rows=rows, columns=len(header), sha256=digest(file), max_scaled_error=worst)


def compare(args, d, source, jar):
    checks = {}
    def run(tag, mode, file, *options, numeric=(), ref=None):
        dest = d/("run_"+tag)
        command = [args.java,"-jar",jar,"table-tools",mode,"--input",file,
                   "--out",dest,"--no-log","--no-config",*options]
        if mode == "import":
            command.extend(["--rscript", args.rscript])
        p = subprocess.run(command, cwd=d, timeout=360, capture_output=True)
        if p.returncode:
            print(p.stderr.decode(errors="replace")[-850:], file=sys.stderr)
            sys.exit(p.returncode)
        require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == 0, tag)
        product = dest/"table.tsv"
        checks[tag] = check(product, d/((ref or tag)+".ref"), numeric)
        return product

    stats = ("mean","median","variance","sd","mad","q25","q75")
    s6 = run("lookup","import",source/"P153.xlsx","--reader","readxl","--sheet","Table S6","--skip","11")
    s7 = run("measurements","import",source/"P153.xlsx","--reader","readxl","--sheet","Table S7","--skip","5")
    w = run("metric_wide","wider",s7,"--names-from","metric")
    metrics = ",".join(list(read(w)[0])[2:])
    long = run("metric_long","longer",w,"--columns",metrics,"--names-to","metric")
    require(read(s7) == read(long), "S7 order or values changed on the round trip")
    run("melt","longer",w,"--columns",metrics,"--names-to","metric","--vary","slowest")
    run("annotated","join",w,"--second",s6,"--by","cell_type","--right-by","cell_type_id",
        "--relationship","many-to-one")
    run("unused","join",s6,"--second",w,"--by","cell_type_id","--right-by","cell_type","--type","anti")
    pair = run("paired","wider",s7,"--names-from","model_name")
    run("by_pair","stats",pair,"--columns",",".join(list(read(pair)[0])[2:]),"--id","metric",numeric=stats)
    run("by_measure","stats",w,"--axis","columns","--columns",metrics,numeric=stats)
    run("alternate","bind",d/"model1.ref","--second",d/"model2.ref","--order","alternate")
    regions = {k:run(k,"import",source/(k+"_regions.txt"),"--reader","readr") for k in ("IBD","UC","CD")}
    run("fread","import",source/"IBD_regions.txt","--reader","data.table",ref="IBD")
    bound = run("bound","bind",regions["IBD"],"--second",regions["UC"],"--id-col","region_file","--labels","IBD,UC")
    # Complete the third source in the same order. Add its tag before appending.
    cd = read(regions["CD"])
    write(d/"tagged.tsv","region_file "+" ".join(cd[0]), [("CD",*record.values()) for record in cd])
    run("all_regions","bind",bound,"--second",d/"tagged.tsv")
    run("frequency","wider",d/"freq.tsv","--names-from","proportion_class","--values-from","frequency,n")
    serial = run("serial","import",d/"serial.csv","--reader","data.table","--delimiter","comma")
    run("renamed","rename",serial,"--columns","chrom,type","--to","chr,COPY_CHANGE")
    for kind in ("inner","left","right","full","semi","anti"):
        for missing in ("na","never"):
            run(kind+"_"+missing,"join",d/"a.tsv","--second",d/"b.tsv","--type",kind,"--by","group,label",
                "--right-by","group,code","--na-matches",missing,"--relationship","many-to-many")
    for key, flag in (("incomplete","false"),("omit","true")):
        run(key,"stats",d/"numbers.tsv","--id","id","--columns","a,b,c,d","--na-rm",flag,numeric=stats)
    for op in ("sum","mean","count"):
        run("repeated_"+op,"wider",d/"repeated.tsv","--aggregate",op,"--fill","-1",numeric=("p","q"))
    left = {r["cell_type"] for r in read(w)}
    right = {r["cell_type_id"] for r in read(s6)}
    return dict(checks=checks, identifiers=dict(s6=len(right), s7=len(left), matched=len(left & right),
                only_s6=sorted(right-left), only_s7=sorted(left-right)))



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source","jar","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    source, jar = args.source.resolve(), args.jar.resolve()
    files = {}
    for name, (url, sha) in sources().items():
        path = source/name
        require(digest(path) == sha, f"Restore original {name} from {url}")
        files[name] = dict(url=url, bytes=path.stat().st_size, sha256=sha)
    results = dict(jar_sha256=digest(jar), inputs=files)
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)
        fixtures(d)
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", source], check=True, cwd=d, timeout=240)
        results["reference_runtime"] = (d/"runtime.txt").read_text().splitlines()
        results.update(compare(args, d, source, jar))
    require(digest(jar) == results["jar_sha256"], "JAR changed")
    report = json.dumps(results, allow_nan=False, ensure_ascii=False, indent=2)
    with args.out.open("x", encoding="utf8") as f:
        f.write(report+"\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime.", exc, file=sys.stderr)
        sys.exit(3)
