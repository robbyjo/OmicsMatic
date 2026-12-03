"""Validate packaged classic Visium edits against deposited selections and independent geometry."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

from loupe_compare import compare


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, help="Fresh validation directory containing fixtures/")
    p.add_argument("jar", type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--test-report", type=Path, required=True)
    p.add_argument("--resume-browser", action="store_true", help="Use completed editor, browser and apply outputs")
    args = p.parse_args()
    root = args.root.resolve()
    fx = root / "fixtures"
    jar = args.jar.resolve()
    controls = {}

    def run(name, options, error=None):
        folder = root / name
        cmd = [args.java, "-jar", str(jar), "loupe-tools", *map(str, options), "--out", str(folder)]
        res = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
        if error is None:
            assert res.returncode == 0 and (folder / "results").is_dir(), (name, res.stderr)
        else:
            assert res.returncode == 2 and not (folder / "results").exists(), (name, res.stderr)
            warn = (folder / "WARNINGS.md").read_text(encoding="utf-8")
            assert error.lower() in warn.lower(), (name, warn)
            controls[name] = res.returncode

    def flags(sample):
        opts = ["--positions", fx / (sample + "-positions.csv")]
        if sample != "paper":
            opts += ["--alignment", fx / (sample + "-alignment.json")]
        return opts

    for sample in ["he", "if", "paper"]:
        base = flags(sample)
        if not args.resume_browser:
            run(sample+"-edit", ["--method","edit", *base, "--scalefactors",fx/(sample+"-scale.json"),
                                 "--resolution","hires","--image",fx/(sample+"-hires.png")])
            subprocess.run(["node", str(Path(__file__).with_name("loupe_browser_control.cjs")),str(root),sample],check=True)
            run(sample+"-applied",["--method","apply",*base,"--edits",root/(sample+"-edits.json")])
            if sample != "paper":
                run(sample+"-fit",["--method","apply",*base,"--landmarks",root/(sample+"-landmarks.tsv")])
        if sample != "paper":
            fids = json.loads((fx/(sample+"-alignment.json")).read_bytes())["fiducial"]
            rows = ["row\tcol\timage_x\timage_y"]
            for i in [0,70,140,210,275,340,415,500,554]:
                f = fids[i]
                rows.append("\t".join(str(f[k]) for k in ["row","col","imageX","imageY"]))
            path = root/(sample+"-reference-landmarks.tsv")
            path.write_text("\n".join(rows)+"\n",encoding="utf-8")
            run(sample+"-reference-fit",["--method","apply",*base,"--landmarks",path])
    run("foreign-edits",["--method","apply",*flags("if"),"--edits",root/"he-edits.json"],"different inputs")
    run("mismatched-image-coordinates",["--method","apply","--positions",fx/"he-positions.csv",
                                         "--alignment",fx/"if-alignment.json"],"matching files")
    rows = (root/"he-reference-landmarks.tsv").read_text().splitlines()
    repeats = root/"duplicate.tsv"
    repeats.write_text("\n".join([rows[0],rows[1],rows[1]])+"\n")
    run("duplicate-landmark",["--method","apply",*flags("he"),"--landmarks",repeats],"duplicate")
    orig = json.loads((fx/"he-alignment.json").read_bytes())
    for name,fields in [("hd",{"oligo":"0000"}),("cytassist",{"cytAssistInfo":{}})]:
        alignment = root/(name+".json")
        alignment.write_text(json.dumps(dict(orig,**fields)))
        run("unsupported-"+name,["--method","apply","--positions",fx/"he-positions.csv","--alignment",alignment],"classic")
    tests=ET.parse(args.test_report).getroot()
    result=dict(java_tests={key:int(tests.get(key)) for key in ("tests","failures","errors","skipped")},
                packaged_jar_sha256=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest(),
                slides=compare(root), negative_controls=controls)
    source_paths=["src/main/java/org/jlinalg/cli/"+n+".java" for n in ["LoupeToolsCli","LoupeSelection","LoupeAlignment"]]
    source_paths+=["src/main/resources/org/jlinalg/cli/loupe-editor.html","src/test/java/org/jlinalg/cli/LoupeToolsCliTest.java"]
    source_paths+=["tools/literature/"+n for n in ["loupe_browser_control.cjs","loupe_compare.py","loupe_qualify.py"]]
    result["source_sha256_lf"]={n:hashlib.sha256(Path(n).read_bytes().replace(b"\r\n",b"\n")).hexdigest() for n in source_paths}
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
