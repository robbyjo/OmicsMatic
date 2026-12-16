"""Install the published first-generation VerifyBamID Linux x86-64 executable and notices."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request

RELEASES = {
    "1.1.1": ("faf20c5e489720982662b3f15866dd5ef2865311", "verifyBamID.1.1.1",
              "480dba52d3ccf2b1f7823a511a9771ad7cce34b8e70f2e3bec353eb0524f7995",
              "verifyBamID.1.1.1_libStatGen.1.0.13.tgz", "4a339f290f4064857f3ecbe6ddbcf046e6036d1ca0edae246101d67b1230e1dd"),
    "1.1.3": ("d128f7c80a284dc194b6a908cbca6ef42429188b", "verifyBamID",
              "d87c34e94633661100564158086710fd4daa6effbd5995da94e7408c2ea159a9",
              "verifyBamIDLibStatGen.1.1.3.tgz", "ac2d4997b8cda510c4dc85da8573e9387600df6e61b9cf12537f92651fdb401c"),
}

def sha(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()

def asset(base, name, digest, target, local):
    if local:
        shutil.copyfile(local/name, target)
    else:
        with urllib.request.urlopen(base+name, timeout=90) as data, target.open("xb") as out:
            shutil.copyfileobj(data, out)
    if sha(target) != digest:
        raise ValueError(f"Unexpected SHA-256 for {name}. Restore the exact official file.")

def install(version, prefix, local):
    commit, binary, exe_sha, source, src_sha = RELEASES[version]
    base = f"https://github.com/statgen/verifyBamID/releases/download/v{version}/"
    if prefix.exists():
        raise ValueError("Supply a new installation prefix or use the existing verified runtime.")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix.parent) as temp:
        stage = Path(temp)/"install"
        (stage/"bin").mkdir(parents=True)
        exe = stage/"bin/verifyBamID"
        archive = Path(temp)/"source.tgz"
        asset(base, binary, exe_sha, exe, local)
        asset(base, source, src_sha, archive, local)
        exe.chmod(0o755)
        with tarfile.open(archive) as tar:
            for member in tar:
                parts = Path(member.name).parts
                if not member.isfile() or ".." in parts or len(parts) < 4:
                    continue
                if parts[-2] != "copyrights" or parts[-3] not in {"verifyBamID","libStatGen"}:
                    continue
                out = stage/"licenses"/parts[-3]/parts[-1]
                out.parent.mkdir(parents=True,exist_ok=True)
                out.write_bytes(tar.extractfile(member).read())
        assert (stage/"licenses/verifyBamID/COPYING").is_file()
        probe = subprocess.run([exe,"--noPhoneHome"],capture_output=True,text=True,timeout=30)
        banner = f"verifyBamID {version} -- verify identity and purity of sequence data"
        if banner not in (probe.stdout+probe.stderr).splitlines():
            raise RuntimeError("The official executable could not report its edition. Check Linux x86-64, libz, and libstdc++.")
        result = {"version":version, "commit":commit, "executable_url":base+binary, "executable_sha256":exe_sha,
                  "source_bundle_url":base+source,"source_bundle_sha256":src_sha, "binary_bytes":exe.stat().st_size,
                  "source_bytes":archive.stat().st_size,"version_banner":banner,"license":"GPL-3.0-or-later (VerifyBamID source headers). Additional notices are retained.",
                  "notice_sha256":{str(f.relative_to(stage)):sha(f) for f in sorted((stage/"licenses").rglob("*")) if f.is_file()}}
        (stage/"INSTALL.json").write_text(json.dumps(result,indent=2)+"\n")
        stage.rename(prefix)
        return result

if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runtime-version",choices=RELEASES,required=True)
    ap.add_argument("--prefix",type=Path,required=True)
    ap.add_argument("--asset-dir",type=Path,help="Offline directory with both unchanged upstream release filenames")
    a=ap.parse_args()
    print(json.dumps(install(a.runtime_version,a.prefix.resolve(),a.asset_dir),indent=2))
