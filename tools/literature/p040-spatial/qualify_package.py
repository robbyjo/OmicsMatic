"""Check user-facing help, skip codes, error output and local test reports for both packaged spatial tools."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile

COMMANDS={"cytomapper":("marker-review","plot-cells","plot-pixels","brush-gate"),
          "imcrtools":("distances","dyads","neighbors","graph","interactions","neighborhoods")}


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src,"sha256").hexdigest()


def verify(java,jar,stage,tests,root):
    stage.mkdir()
    prefix=[java,"-jar",str(jar.resolve())]
    def run(*args):
        return subprocess.run([*prefix,*args,"--no-config","--no-log"],capture_output=True,text=True)
    help_text={}
    for tool,operations in COMMANDS.items():
        for op in operations:
            r=run(tool,op,"--help")
            assert r.returncode==0 and tool+" "+op in r.stdout, (tool,op,r.stdout,r.stderr)
            help_text[tool+" "+op]=hashlib.sha256(r.stdout.encode()).hexdigest()
    sheet=stage/"wrong.tsv"
    sheet.write_text("wrong\tcolumns\na\tb\n",encoding="utf8")
    channel_sheet=stage/"channels.tsv"
    channel_sheet.write_text("marker\timage\tpage\nCD8a\tabsent.tif\t1\n",encoding="utf8")
    cases={}
    for name,tool,args,code in [
        ("missing_cells","imcrtools",["distances","--cells",str(stage/"absent.tsv"),"--target","DC"],3),
        ("invalid_cells","imcrtools",["distances","--cells",str(sheet),"--target","DC"],2),
        ("missing_mask","cytomapper",["marker-review","--mask",str(stage/"absent.tif"),"--channels",str(channel_sheet)],3)]:
        out=stage/name
        r=run(tool,*args,"--out",str(out))
        assert r.returncode==code,(name,r.returncode,r.stdout,r.stderr)
        warning=(out/"WARNINGS.md").read_text(encoding="utf8")
        assert ("SKIP3" if code==3 else "FAIL2") in warning
        assert not (out/"distances.tsv").exists() and not (out/"markers.tsv").exists()
        cases[name]={"exit_code":code,"warnings_sha256":sha(out/"WARNINGS.md")}
    tests_by_class={}
    for name in ("CytomapperCliTest","ImcRtoolsCliTest"):
        full="org.jlinalg.cli."+name
        att=ET.parse(tests/("TEST-"+full+".xml")).getroot().attrib
        cnt={k:int(att[k]) for k in ("tests","failures","skipped","errors")}
        assert cnt["tests"]>=4 and not any(cnt[k] for k in ("failures","skipped","errors"))
        tests_by_class[full]=cnt
    files={}
    with zipfile.ZipFile(jar) as z:
        for path in ("org/jlinalg/imcrtools/run.R","org/jlinalg/cytomapper/render.R","org/jlinalg/cytomapper/brush.R"):
            body=z.read(path)
            assert body==(root/"src/main/resources"/path).read_bytes(),path
            files[path]=hashlib.sha256(body).hexdigest()
    return dict(status="PASS",jar_sha256=sha(jar),help=help_text,warning_cases=cases,tests=tests_by_class,packaged_resources=files)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("jar","stage","tests","root"):
        p.add_argument("--"+flag,type=Path,required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    print(json.dumps(verify(a.java,a.jar,a.stage.resolve(),a.tests,a.root),indent=2))
