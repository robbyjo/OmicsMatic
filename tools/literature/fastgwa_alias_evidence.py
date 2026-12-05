"""Recheck the original binary fastGWA evidence supporting the GCTA family alias."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/literature"
DEST = BASE / "fastgwa/QUALIFICATION.json"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def evidence():
    archive = BASE / "gcta-workflow-development/evidence.zip"
    profile = json.loads((archive.parent / "PROFILE.json").read_bytes())
    if sha(archive.read_bytes()) != profile["evidence_archive"]["sha256"]:
        raise ValueError("Published GCTA workflow evidence changed")
    admission = json.loads((BASE / "gcta-catalog-admission/QUALIFICATION.json").read_bytes())["result"]
    if admission["saved_actual_invocations"] != 75 or admission["saved_global_capture_verifications"] != 246:
        raise ValueError("Enclosing GCTA global validation differs")
    by_os = {}
    with zipfile.ZipFile(archive) as z:
        names = [n for n in z.namelist() if "fastgwa" in n.lower()]
        if len(names) != 233:
            raise ValueError("Unrecognized historical fastGWA evidence")
        audit = json.loads(z.read("current/independent-model-audit-1/FASTGWA.json"))["results"]
        for host in ("windows", "linux"):
            model, = [r for r in audit if r["host"] == host]
            prefix = "current/fastgwa-loaded-corrected-2/" + host + "/"
            raw = {}
            for mode, flag in [("direct-association", "--fastGWA-mlm-binary"), ("loaded-association", "--load-model")]:
                proof = json.loads(z.read(prefix + mode + "/PROCESS.json"))
                if proof["exit_code"] != 0 or flag not in proof["command"]:
                    raise ValueError("Original GCTA command did not complete: " + prefix + mode)
                raw[mode] = z.read(prefix + mode + "/result.fastGWA")
            direct = raw["direct-association"]
            rows = list(csv.DictReader(io.StringIO(direct.decode()), delimiter="\t"))
            if (direct != raw["loaded-association"] or len(rows) != model["association_rows"] or len(rows) != 4096 or
                    model["samples"] != 512 or not model["all_SPA_converged"] or not model["loaded_vs_direct_scientific_tokens_identical"]):
                raise ValueError("Original direct/loaded fit comparison differs on " + host)
            by_os[host] = dict(samples=model["samples"], variant_rows=len(rows), all_SPA_converged=True,
                               direct_and_loaded_same_sha256=sha(direct), tao=model["tao"], gamma=model["gamma"])
    code = ROOT / "src/main/java/org/jlinalg/cli"
    if '"FASTGWA_BINARY"' not in (code / "GctaWorkflowContracts.java").read_text() or '"gcta-tools"' not in (code / "JLinAlgCli.java").read_text():
        raise ValueError("The public operation is absent")
    return dict(tool="fastGWA", family="GCTA", mode="FASTGWA_BINARY", version="1.94.1",
                original_control=by_os, historical_zip_members_with_fastgwa_in_name=len(names),
                source_archive_sha256=sha(archive.read_bytes()), existing_global_checks="docs/literature/gcta-catalog-admission/QUALIFICATION.json",
                status="Rechecked saved scientific outputs and the already qualified GCTA global route.",
                analysis_scope="Generated 512-sample original GCTA control. The 4,096 variants reflect this test population.",
                P140="Reported GCTA 1.91.7beta was released October 8, 2018. Yang Lab added fastGWA April 1, 2019 in 1.92.1beta5 and fastGWA-GLMM June 1, 2021 in 1.93.3beta. The study-exact executable is unresolved.",
                release_history="https://yanglab.westlake.edu.cn/software/gcta/")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = evidence()
    if args.write:
        DEST.parent.mkdir(parents=True, exist_ok=True)
        DEST.write_bytes((json.dumps(result, indent=2) + "\n").encode())
    elif json.loads(DEST.read_bytes()) != result:
        raise ValueError("Saved fastGWA alias evidence differs")
    print("Verified original direct and loaded binary associations on Windows and Linux.")
