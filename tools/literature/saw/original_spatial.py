"""Replay original SAW tissue registration, GEF construction and CPU cell masks without the Java adapter."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile


def run(args):
    work = args.work.resolve()
    refs = args.refs.resolve()
    runtime = args.runtime.resolve()
    mode = args.mode
    folders = {"bin":"block-direct", "cells":"large-direct", "tissue-masked":"tissue-masked-without-dnb",
               "tissue-expression":"tissue-expression-without-dnb", "tissue-dnb":"matched-dnb-direct",
               "registration":"direct-register-tissue", "segment":"ssdna-positive"}
    dest = work / folders[mode]
    if mode != "segment":
        dest.mkdir(parents=True, exist_ok=False)
    files = "C02533C1"
    block = work / ("kidney-block" if mode == "bin" else "kidney-4096")

    with tempfile.TemporaryDirectory(prefix="saw-") as tmp:
        env = dict(os.environ, SAW_TMPDIR=tmp, OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4")
        def launch(name, *command):
            with (dest / (name+".log")).open("xb") as log:
                subprocess.run([runtime/"bin/exec", *map(str, command)], cwd=dest, env=env,
                               stdout=log, stderr=subprocess.STDOUT, check=True)

        def bgef(raw, output):
            launch("bin", "cellCut", "bgef", "-i", raw, "-o", output, "-O", "Transcriptomics",
                   "-b", "1,20,50", "-t", 4)

        if mode in ("bin", "cells"):
            gef = dest / (files+".raw.gef")
            bgef(block/"block.gem", gef)
            if mode == "cells":
                (dest/"correction").mkdir()
                launch("cell", "cellCut", "cgef", "-i", gef, "-m", block/"cell-mask.tif", "-o", dest/"cellbin.gef")
                launch("correct", "cellCorrect", "-i", gef, "-m", block/"cell-mask.tif",
                       "-d", 10, "-o", dest/"correction")
        elif mode.startswith("tissue-"):
            source = work/"large-direct"/(files+".raw.gef")
            extra = []
            if mode == "tissue-dnb":
                block = work/"matching-lane-final"
                source = block/"raw.gef"
                extra.extend(["--dnbfile", block/"dnb.tsv"])
            if mode != "tissue-expression":
                extra.extend(["-s", block/"tissue-mask.tif"])
            launch("direct", "tissueCut", "-i", source, *extra, "--sn", files, "-O", "Transcriptomics",
                   "-d", "-t", 4, "-o", dest)
            out = work/"verified-tissue-bins"
            out.mkdir(exist_ok=True)
            bgef(dest/(files+".tissue.gef"), out/(mode.split("-")[-1]+".gef"))
        elif mode == "registration":
            prefix = files+"_SC_20231031_203806_3.0.0"
            tiles = refs/(prefix+".tar.gz")
            launch("direct", "register", "-i", tiles, "-c", refs/(prefix+".ipr"), "-v", refs/(files+".gef"),
                   "-w", "False", "--core", 8, "-o", dest)
            record, = dest.glob("*.ipr")
            launch("extract", "imageTools", "ipr2img", "-i", tiles, "-c", record, "-d", "tissue",
                   "-r", "True", "-o", dest)
        else:
            code = ("import sys,tifffile; from cellbin.modules.cell_segmentation import CellSegmentation; "
                    "model=CellSegmentation(sys.argv[3],gpu='-1',num_threads=4); "
                    "tifffile.imwrite(sys.argv[2],model.run(tifffile.imread(sys.argv[1])),compression='zlib')")
            weight = "/opt/saw_v7.0.0_software/pipeline/register/register-v4.3.1/weights/cellseg_bcdu_SHDI_221008_tf.onnx"
            # The image publishes the Python CellBin namespace alongside the register executable.
            code = "import sys; sys.path.insert(0,'/opt/saw_v7.0.0_software/pipeline/register/cellbin-cellbin_1.2.0.16'); " + code
            launch("direct", "python3", "-c", code, dest/"registered.tif", dest/"direct.tif", weight)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "refs", "runtime"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--mode", choices=["bin","cells","segment","tissue-masked","tissue-expression","tissue-dnb","registration"], required=True)
    run(p.parse_args())
