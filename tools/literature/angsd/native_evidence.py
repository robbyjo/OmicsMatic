"""Summarize the public human benchmark and remove the published feature's reproducible software scratch."""
import argparse
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat

ROOT=Path("/tmp/omicsmatic-angsd-native-20261208")
BASE=Path.home()/".local/share/omicsmatic/angsd/native-verification"
CASES=("NA12889","HG00096","measured-mix","stable-mix","transversions","high-depth","skip-method1-ml","full-jack","alt-seed")


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def save(path,data):
    with path.open("x") as f:json.dump(data,f,indent=2,allow_nan=False);f.write("\n")


def summary():
    reports={}
    jar=sha(ROOT/"transport/verified.jar")
    for name in CASES:
        item=json.loads((ROOT/"final"/name/"comparison.json").read_bytes())
        assert item["case"]==name and item["status"]=="PASS" and item["package_sha256"]==jar
        assert item["matching_windows"]>0 and item["matching_position_count_records"]==9*item["matching_windows"]
        assert len(item["all_four_estimator_rows"])==16 and all(row["agrees"] for row in item["all_four_estimator_rows"])
        reports[name]=item
    end=json.loads((ROOT/"end-to-end/comparison.json").read_bytes())
    assert end["status"]=="PASS" and end["package_sha256"]==jar and end["decompressed_counts_equal"] and end["all_site_and_estimator_tables_equal"]
    return {"status":"PASS","jar_sha256":jar,"cases":reports,"bam_to_estimate":end,
            "qualification":"Measured public 1000 Genomes human X read counts. The mixture combines NA12889 with a deterministic subset of HG00096 templates and is a software control. Case totals across filter, release and seed checks reuse the same individuals.",
            "numeric_test":"Compared every MoM, ML and site-jackknife SE using the source print precision and a 5e-13 absolute floor at numerical zero. Compared every accepted coordinate and all four observed base depths exactly."}


def public_summary(full):
    cases=list(full["cases"].values())
    accepted=sum(len(v["all_four_estimator_rows"]) for v in cases)
    return {"status":"PASS","package_sha256":full["jar_sha256"],"comparison_profiles":len(cases),
            "matched_numeric_fields":accepted,"matched_position_count_records_across_profiles":sum(v["matching_position_count_records"] for v in cases),
            "matched_site_windows_across_profiles":sum(v["matching_windows"] for v in cases),
            "native_bam_to_estimate":full["bam_to_estimate"],"models_per_profile":4,"numeric_fields_per_model":4,
            "checks":"Exact informative positions, all four observed base counts, panel frequency orientation, both point estimators and both jackknife uncertainties. Repeated configurations use some of the same public inputs.",
            "profiles":"Two individual human X controls and a controlled read mixture; both releases, alternate sampling seed, transversions, depth thresholds, full jackknife and requested ML skipping.",
            "source_display_tolerance":full["numeric_test"],
            "private_recovery":"The authorized host retains all per-case scientific comparison records in ~/.local/share/omicsmatic/angsd/native-verification/detailed-comparisons.json. Original individual measurements stay private."}


def idle():
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if int(proc.name)==os.getpid() or proc.stat().st_uid!=os.getuid():continue
            used=[(proc/"cmdline").read_bytes().decode(errors="replace")]
            for f in [proc/"cwd",*(proc/"fd").iterdir()]:
                try:used.append(os.readlink(f))
                except FileNotFoundError:pass
            assert all(str(ROOT) not in x for x in used),"Active task files "+proc.name
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue


def retire(commit,published_hash,analytic_hash):
    assert len(commit)==40 and all(c in "0123456789abcdef" for c in commit)
    report=BASE/"comparison.json"
    full=summary()
    private=BASE/"detailed-comparisons.json"
    assert json.loads(private.read_bytes())==full
    assert sha(report)==published_hash and json.loads(report.read_bytes())==public_summary(full)
    assert sha(ROOT/"analytic-verification.json")==analytic_hash
    allowed={"dev","final","native_analytic.py","analytic-verification.json","end-to-end","native_end_to_end.py","native_compare.py","native_evidence.py","transport","early-HG00096","early-NA12889","early-measured-mix"}
    assert {p.name for p in ROOT.iterdir()}==allowed
    assert {p.name for p in (ROOT/"final").iterdir()}==set(CASES)
    assert {p.name for p in (ROOT/"transport").iterdir()}=={"delta.zip","base.json.z","target.sha256","verified.jar","transfer.py"}
    assert sha(ROOT/"transport/verified.jar")==(ROOT/"transport/target.sha256").read_text().strip()
    idle()
    size=allocated=files=0
    for path in ROOT.rglob("*"):
        st=path.lstat()
        assert path.resolve()==path and path.is_relative_to(ROOT) and st.st_uid==os.getuid() and st.st_dev==ROOT.stat().st_dev
        assert stat.S_ISDIR(st.st_mode) or stat.S_ISREG(st.st_mode)
        allocated+=st.st_blocks*512
        if path.is_file():files+=1;size+=st.st_size
    assert not (BASE/"cleanup.json").exists()
    before=shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after=shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(BASE/"cleanup.json",dict(publication=commit,utc=datetime.now(timezone.utc).isoformat(),status="PASS",
         removed_root=str(ROOT),removed_top_level=sorted(allowed),regular_files=files,logical_bytes=size,allocated_bytes=allocated,
         before=before,after=after,measured_free_change=after-before,active_consumers=0,scientific_summary_sha256=published_hash,private_comparisons_sha256=sha(private),analytic_verification_sha256=analytic_hash,
         recovery="Use the generation-pinned public references and the source and package hashes identified in the published original and native receipts. These stages contain reproducible software checks; primary actual study material is handled in separate study receipts."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("summarize","retire"));p.add_argument("--commit");p.add_argument("--published-sha256");p.add_argument("--analytic-sha256")
    a=p.parse_args();os.umask(0o077)
    if a.action=="summarize":
        BASE.mkdir(parents=True,exist_ok=True,mode=0o700)
        full=summary()
        save(BASE/"detailed-comparisons.json",full)
        assert json.loads((BASE/"detailed-comparisons.json").read_bytes())==full
        save(BASE/"comparison.json",public_summary(full))
        print("Qualified",len(CASES),"source comparison profiles")
    else:retire(a.commit,a.published_sha256,a.analytic_sha256)
