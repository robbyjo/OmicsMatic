"""Run and compare the original P040 Figure 1E and 1J visualizations through OmicsMatic."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_tsv(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def specifications(study, styles, series):
    pair = ["P016_8", "P007_9"]
    path = lambda folder, filename: str(folder/filename)
    def image(files, names, style):
        return ["--images",path(files,"images.rds"),"--channels",names,"--pixel-style",str(styles/style)]
    def labels(files, source, key):
        return ["--masks",path(files,"masks.rds"),"--cells",str(source),"--cells-key","ID",
                "--cell-key","ObjectNumber","--phenotype-key",key]
    triple = "CD11c,CD8a,CD68"
    # The 1E qualification uses the three complete published objects directly.
    raw = ["--images",path(study,"images_spe.rds"),"--channels",triple,"--pixel-style",str(styles/"P040-FIG1E-PIXELS.tsv")]
    cells = ["--masks",path(study,"masks_spe.rds"),"--cells",path(study,"spe_TDLN_Mela.rds"),"--cells-key","ID",
             "--cell-key","ObjectNumber","--phenotype-key","celltype_level1","--palette-metadata","color_vectors"]
    yield "fig1e-pixels",pair,"plot-pixels",raw
    yield "fig1e-cells",pair,"plot-cells",cells
    roster = (series/"rois.txt").read_text().splitlines()
    assert len(roster) == len(set(roster)) == 59
    cell = series/"cells.rds"
    pixels = image(series,triple,"P040-FIG1J-PIXELS.tsv")
    main = labels(series,cell,"celltype_level1")
    distance = labels(series,cell,"Distance_to_CD8_DC_dyad_binned")
    separate = ["--roi-mode","separate"]
    yield "fig1j-cells",roster,"plot-cells",main+separate+["--outline-key","outline","--palette-metadata","color_vectors"]
    yield "fig1j-distance",roster,"plot-cells",distance+separate+["--outline-key","outline","--palette-metadata","color_vectors:outline"]
    yield "fig1j-overlay",roster,"plot-pixels",pixels+distance+separate
    yield "fig1j-pixels",roster,"plot-pixels",pixels+separate
    for channel in ("CD8a","CD11c","CD68"):
        style = "P040-FIG1J-CD11C.tsv" if channel=="CD11c" else "P040-FIG1J-PIXELS.tsv"
        yield "fig1j-"+channel,roster,"plot-pixels",image(series,channel,style)+separate


def run(args, jobs):
    args.out.mkdir()
    output = []
    def render(spec):
        panel,rois,operation,opts = spec
        case = panel+"-"+rois[0]
        out = args.out/case
        cmd = [str(args.java),"-Xmx768m","-jar",str(args.jar),"cytomapper",operation,"--roi",",".join(rois),*opts,
               "--rscript",str(args.rscript),"--out",str(out),"--no-config","--no-log"]
        with (args.out/(case+".log")).open("x") as log:
            result = subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f"{case}: exit {result.returncode}. Inspect {out/'WARNINGS.md'} and original.log")
        runtime = read_tsv(out/"runtime.tsv")
        if [r["roi"] for r in runtime]!=rois:
            raise ValueError("ROI order changed: "+case)
        for row in runtime:
            row["panel"] = panel
            row["raster_path"] = str(out/(row["image_prefix"]+".rds"))
            row["png_sha256"] = sha(out/(row["image_prefix"]+".png"))
        return runtime
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(render,jobs):
            output.extend(result)
    checks = args.out/"rendered.tsv"
    with checks.open("x",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(output[0]),delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(output)
    (args.out/"render-state.json").write_text(json.dumps({"jar_sha256":sha(args.jar),"runtime_table_sha256":sha(checks)}),encoding="utf8")


def compare(args, jobs):
    state=json.loads((args.out/"render-state.json").read_bytes())
    checks=args.out/"rendered.tsv"
    assert state["jar_sha256"]==sha(args.jar) and state["runtime_table_sha256"]==sha(checks)
    output=read_tsv(checks)
    src = {(r["panel"],r["roi"]):r for r in read_tsv(args.reference/"reference.tsv")}
    expected = {(panel,roi) for panel,rois,_,_ in jobs for roi in rois}
    assert set(src)==expected and len(expected)==sum(len(rois) for _,rois,_,_ in jobs)
    assert (args.reference/"figure1j-rois.txt").read_text().splitlines() == (args.series/"rois.txt").read_text().splitlines()
    r = subprocess.run([str(args.rscript),"--vanilla",str(args.check_r),str(checks),str(args.out/"raster-hashes.tsv")],
                       capture_output=True,text=True)
    if r.returncode:
        raise RuntimeError(r.stderr)
    compared = []
    for row in read_tsv(args.out/"raster-hashes.tsv"):
        oracle=src[(row["panel"],row["roi"])]
        assert all(row[c]==oracle[c] for c in ("sha256","width","height","rgb_values")), (row,oracle)
        compared.append({k:row[k] for k in ("panel","roi","width","height","rgb_values","sha256")})
    assert len(compared)==len(src)
    return dict(status="PASS",jar_sha256=sha(args.jar),original_reference_sha256=sha(args.reference/"reference.tsv"),
                reference_script_sha256=sha(args.ref_script),plot_checker_sha256=sha(args.check_r),
                source_figure1_rmd_sha256="12294a81aa1d92a4c80a1c18dcff4334378c3d6b6f81823528a3a2c1520b3248",
                figure1e_rois=2,figure1j_rois=len((args.reference/"figure1j-rois.txt").read_text().splitlines()),
                packaged_cli_invocations=len(jobs),upstream_plot_calls=2+7*len((args.reference/"figure1j-rois.txt").read_text().splitlines()),raster_comparisons=len(compared),rgb_values_compared=sum(int(r["rgb_values"]) for r in compared),
                package_versions=sorted({r["cytomapper"] for r in output}),comparisons=compared)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("java","jar","rscript","styles","study","reference","series","out","receipt","check-r","ref-script"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--mode",choices=["all","render","verify"],default="all")
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args()
    if a.workers<1:
        p.error("--workers must be positive")
    if a.receipt.exists():
        p.error("Choose a new qualification receipt")
    jobs = list(specifications(a.study,a.styles,a.series))
    if a.mode in ("all","render"):
        run(a,jobs)
    if a.mode=="render":
        print("Rendering complete. Use --mode verify to compare with the original study.")
        raise SystemExit(0)
    result = compare(a,jobs)
    with a.receipt.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2);f.write("\n")
