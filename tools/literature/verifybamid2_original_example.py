"""Run the release authors' public HG00098 chromosome 20 example on two unmodified builds."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(cmd, log):
    with log.open("w") as stream:
        job = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT)
    return job.returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("example", "release", "source-build", "jar", "out", "receipt"):
        ap.add_argument("--" + key, type=Path, required=True)
    a = ap.parse_args()
    for key, value in vars(a).items():
        setattr(a, key, value.resolve())
    a.out.mkdir(parents=True, exist_ok=False)
    prefix = a.example / "hapmap_3.3.b37.dat"
    bam, ref = a.example / "test.bam", a.example / "chr20.fa.gz"
    controls = {}
    for label, exe in [("official_release_asset",a.release),("unmodified_source_system_htslib",a.source_build)]:
        runs, accepted = [], {"direct": [], "packaged": []}
        fields = {}
        for replicate in range(3):
            case = a.out / f"{label}-{replicate+1}"
            case.mkdir()
            stem, dst = case / "stock", case / "packaged"
            direct = run([exe,"--DisableSanityCheck","--SVDPrefix",prefix,"--BamFile",bam,"--Reference",ref,
                          "--NumThread","1","--Seed","12345","--OutputPileup","--Output",stem],case/"direct.log")
            packaged = run(["java","-jar",a.jar,"verifybamid2","estimate-original","--bam",bam,"--reference",ref,
                            "--svd-prefix",prefix,"--disable-sanity-check","true","--output-pileup","true",
                            "--threads","1","--seed","12345","--executable",exe,"--out",dst,"--no-log","--no-config"],case/"packaged.log")
            assert direct in (0,-11) and packaged in (0,2), (label,replicate,direct,packaged)
            observed = {"replicate":replicate+1,"direct_exit":direct,"packaged_exit":packaged}
            for mode, status, root in [("direct",direct,stem),("packaged",packaged,dst/"result")]:
                files = {ext:Path(str(root)+"."+ext) for ext in ("selfSM","Ancestry","Pileup")}
                if status:
                    if mode == "packaged":
                        assert not any(f.exists() for f in files.values()) and (dst/"WARNINGS.md").is_file()
                    observed[mode+"_accepted"] = False
                    continue
                hashes = {k:sha(f) for k,f in files.items()}
                accepted[mode].append(hashes)
                observed[mode+"_accepted"] = True
                h, row = files["selfSM"].read_text().splitlines()
                fields = dict(zip(h.split("\t"),row.split("\t"),strict=True))
                assert fields["#SEQ_ID"]=="HG00098"
                if mode == "packaged":
                    assert "disabled explicitly" in (dst/"WARNINGS.md").read_text()
            runs.append(observed)
        valid = accepted["direct"] + accepted["packaged"]
        assert all(v == valid[0] for v in valid) if valid else True
        controls[label] = {"executable_sha256":sha(exe),"repetitions":runs,"accepted_direct":len(accepted["direct"]),
                           "accepted_packaged":len(accepted["packaged"]),"outputs":valid[0] if valid else {},
                           "scientific_fields":fields,"unfiltered_sparse_input_warning":True,
                           "zero_exit_direct_and_package_fully_compared":bool(accepted["direct"] and accepted["packaged"])}
    both = [v["outputs"] for v in controls.values() if v["outputs"]]
    assert not both or all(v==both[0] for v in both)
    inputs = [bam,ref,Path(str(bam)+".bai"),Path(str(ref)+".fai"),Path(str(ref)+".gzi")]
    inputs += [Path(str(prefix)+"."+ext) for ext in ("bed","UD","mu")]
    receipt = {"jar_sha256":sha(a.jar),"verifier_sha256":sha(Path(__file__)),
               "public_source":"https://github.com/Griffan/VerifyBamID/tree/83a1c936ef2e1a8c9e78ed2d2e2d328adf0c6447/resource/test",
               "input_sha256":{p.name:sha(p) for p in inputs},"cases":controls,
               "scope":"Original web-distributed HG00098 chromosome-20 example with sanity checking explicitly disabled as in the upstream test. This sparse example cannot establish a cohort exclusion."}
    a.receipt.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__ == "__main__":
    main()
