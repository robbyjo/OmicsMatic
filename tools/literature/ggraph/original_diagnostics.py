"""Exercise upstream graphics failures and missing runtime diagnostics through the packaged CLI."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def invoke(argv, expected):
    result = subprocess.run([str(x) for x in argv], stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if result.returncode != expected:
        raise ValueError(f"Expected exit {expected}, got {result.returncode}: {result.stdout[-1000:]}")
    return result.stdout


def validate(jar, rscript, reference, root, out):
    root.mkdir(parents=True, exist_ok=False)
    inp = root / "input"
    inp.mkdir()
    (inp/"nodes.tsv").write_text("name\tcolor\tsize\tlabel\tfont\tlabel.cex\nA\tbadcolour37\t3\tA\t2\t1\nB\twhite\t4\tB\t4\t0.6\n")
    (inp/"edges.tsv").write_text("from\tto\timportance\nA\tB\t0.6\n")
    (inp/"coords.tsv").write_text("name\tx\ty\nA\t0\t0\nB\t1\t1\n")
    direct = invoke([rscript,"--vanilla",reference,inp,"p100-fig4d","manual","png","7",root/"literal"],1)
    if "badcolour37" not in direct or "unknown colour name" not in direct.lower():
        raise ValueError("The direct original failure did not come from the colour parser")
    cases = {}
    for name, target, opts, code, expected in [
        ("literal_ggraph_graphics_error",rscript,
         ["--style","p100-fig4d","--layout","manual","--coordinates",inp/"coords.tsv",
          "--format","png","--node-fill","color","--edge-width","importance","--node-label-size","label.cex"],
         2,"badcolour37"),
        ("missing_selected_runtime",root/"absent-Rscript",["--style","arc"],3,"rscript")]:
        destination = root / name
        output = invoke(["java","-jar",jar,"ggraph","render-original","--nodes",inp/"nodes.tsv",
                         "--edges",inp/"edges.tsv","--rscript",target,"--out",destination,*opts],code)
        files = sorted(p.name for p in destination.iterdir())
        messages = output + "".join(p.read_text(errors="replace") for p in destination.iterdir()
                                     if p.is_file() and p.stat().st_size < 100000)
        if expected.lower() not in messages.lower() or any(
                p.startswith(("graph.","edge-paths.","node-labels.","layout.","node-points.")) for p in files):
            raise ValueError(f"Diagnostic or failure cleanup mismatch for {name}: {files}")
        cases[name] = {"packaged_exit":code,"scientific_products":0,
                       "diagnostic_present":True,"diagnostic_files":files}
    cases["literal_ggraph_graphics_error"].update(
        direct_exit=1, same_upstream_colour_error=True, source_error="Unknown colour name: badcolour37")
    if list(root.glob(".omicsmatic-ggraph-runtime-*")):
        raise ValueError("A private R runtime workspace leaked")
    with jar.open("rb") as source:
        digest = hashlib.file_digest(source,"sha256").hexdigest()
    with out.open("x") as stream:
        json.dump({"status":"PASS","jar_sha256":digest,"cases":cases,"remaining_private_workspaces":0},
                  stream,indent=2)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","rscript","reference","root","out"):
        parser.add_argument("--"+name,type=lambda v:Path(v).resolve(), required=True)
    validate(**vars(parser.parse_args()))
