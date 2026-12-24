# SPDX-License-Identifier: GPL-3.0-or-later
"""Optional larger synthetic comparison. No All of Us data are accessed."""
import argparse
import json
from pathlib import Path
from verify import compare, extract, fixture, HERE, NOTEBOOK, run, sha


def validate(a):
    folder = a.out.resolve()
    jar = a.jar.resolve()
    fixture(folder,n=171635,scale=.01,ties=True)
    control = folder/"r"
    control.mkdir()
    extract(a.notebook,control)
    raw = folder/"wide.tsv"
    run([a.rscript,"--vanilla",HERE/"reference.R",control,raw],folder)
    flags = [a.java,"-Xmx2g","-jar",jar,"prs-validation","calibrate","--no-config","--no-log"]
    run([*flags,"--input",raw,"--out","wide"],folder)
    stats = compare(control,folder/"wide")
    assert stats["score"]["rows"]==171614
    assert stats["deciles"]["rows"]==60
    result = dict(jar_sha256=sha(jar),synthetic=True,notebook_sha256=NOTEBOOK,script_sha256=sha(Path(__file__)),
                  reference_sha256=sha(HERE/"reference.R"),verifier_sha256=sha(HERE/"verify.py"),
                  input_rows=171635,input_sha256=sha(raw),validation=stats)
    (folder/"scale.json").write_text(json.dumps(result,indent=2)+"\n")
    print(stats)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable validation assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--notebook",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    validate(p.parse_args())
