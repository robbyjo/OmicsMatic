"""Recheck the three P117 reports after the original-run warning-only package change."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
from study_storage import ROOT, DEST, sha, snapshot, verify, write


def run(jar, digest, release=False):
    jar = jar.resolve()
    assert sha(jar) == digest
    previous = json.loads((ROOT / "STUDY-PACKAGE.json").read_bytes())
    saved = json.loads((DEST / "scratch.json").read_bytes())
    start = snapshot()
    script="study_final_replay.py"
    label="release-replay" if release else "final-warning-replay"
    if release:
        assert set(start)==set(saved) and (DEST/script).is_file()
        assert all(start[k]==v for k,v in saved.items() if k!=script)
    else:
        assert set(start)-set(saved)=={script}
        assert all(start[k]==v for k,v in saved.items())
    private = verify()
    products={}
    for profile in ["certified", "as-printed", "frequency-expanded"]:
        fresh = ROOT / label / profile
        subprocess.run(["java","-jar",str(jar),"numbat","clone-composition",
                        "--input",str(ROOT/"private"/(profile+".tsv")),"--out",str(fresh)],check=True)
        name = "package/"+profile+"/composition.tsv"
        after = fresh / "composition.tsv"
        assert after.read_bytes() == (ROOT/name).read_bytes()
        assert sha(after) == previous["comparisons"][profile]["result_sha256"] == private[name][1]
        products[profile] = dict(bytes=after.stat().st_size,sha256=sha(after),
                                 data_rows=len(after.read_text().splitlines())-1)
    report = dict(status="PASS",previous_jar_sha256=previous["jar_sha256"],
                  final_jar_sha256=digest,byte_identical_tables=3,products=products,
                  custody="All three scientific tables have the same bytes as the previously read-back private archive. Repeated outputs are enumerated for postpublication cleanup.")
    receipt=ROOT/("STUDY-RELEASE-PACKAGE.json" if release else "STUDY-FINAL-PACKAGE.json")
    write(receipt,report)
    shutil.copy2(receipt,DEST/receipt.name)
    shutil.copy2(ROOT/script,DEST/("study_release_replay.py" if release else script))
    final=snapshot()
    added=set(final)-set(saved)
    assert all(k in {receipt.name,script} or k.startswith(label+"/") for k in added)
    assert all(final[k]==v for k,v in start.items())
    shutil.copy2(DEST/"scratch.json", DEST/("scratch-before-release.json" if release else "scratch-before-warning.json"))
    write(DEST/"scratch.json",final)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("jar",type=Path)
    parser.add_argument("--sha256",required=True)
    parser.add_argument("--release",action="store_true",help="Verify a later release alongside the earlier warning build.")
    a=parser.parse_args()
    run(a.jar,a.sha256,a.release)
