"""Prove that a release JAR preserves the original detector adapter and all observed science/diagnostics."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import sys
import zipfile
import original_comparison
import original_diagnostics
from original_install import sha

def main(work,oldjar,jar):
    old=json.loads((work/"ORIGINAL-COMPARISON.json").read_text());newsha=sha(jar)
    assert old["jar_sha256"]==sha(oldjar)
    tag="release-"+newsha[:12]
    with zipfile.ZipFile(oldjar) as previous,zipfile.ZipFile(jar) as current:
        names=sorted(n for n in previous.namelist() if n.startswith("org/jlinalg/cli/IbisOriginal") and n.endswith(".class"))
        assert names and all(previous.read(n)==current.read(n) for n in names)
        classes={n:hashlib.sha256(current.read(n)).hexdigest() for n in names}
    evidence=work/"published"/tag
    evidence.mkdir()
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        a=pool.submit(original_comparison.main,work,jar,tag,evidence/"comparison.json")
        b=pool.submit(original_diagnostics.main,work,jar,tag,evidence/"diagnostics.json")
        a.result();b.result()
    new=json.loads((evidence/"comparison.json").read_text());diag=json.loads((evidence/"diagnostics.json").read_text())
    olddiag=json.loads((work/"ORIGINAL-DIAGNOSTICS.json").read_text());assert diag["cases"]==olddiag["cases"]
    for k,v in new["profiles"].items():
        before=old["profiles"][k]
        assert v["rows"]==before["rows"] and v["expected_warning"]==before["expected_warning"]
    report={"status":"PASS","original_qualification_jar_sha256":old["jar_sha256"],"publication_jar_sha256":newsha,
            "unchanged_original_classes":classes,"scientific_profiles":sorted(new["profiles"]),
            "complete_original_output_products_matched":sum(len(v["product_comparisons"]) for v in new["profiles"].values()),
            "source_row_counts_match_initial_qualification":True,"identical_failure_diagnostics":sorted(diag["cases"]),
            "scope":"Replayed every packaged original call and checked against existing independent source outputs. Verified the complete byte streams for BSEG and complete row multisets for text. The original scientific custody archive and its inputs are unchanged."}
    restored=work/"observed/recovery/observed"
    if restored.is_dir():
        hash_pairs={}
        for ext in ("bed","bim","fam"):
            filename="cohort."+ext
            rebuilt=sha(restored/filename)
            assert rebuilt==sha(work/"observed"/filename)
            hash_pairs[filename]=rebuilt
        report["independent_Figshare_recovery_verified"]=hash_pairs
    (work/"ORIGINAL-PUBLICATION.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(*(Path(x).resolve() for x in sys.argv[1:]))
