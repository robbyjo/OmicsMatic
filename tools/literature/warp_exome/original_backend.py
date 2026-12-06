"""Install the pinned Cromwell engines and configure the verified WARP PRoot backend in a private prefix."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request

ENGINES = {
    "cromwell-85.jar": "100f6c61df72b4079b3ad0f03e8f73e6e2c0afe99d212ec8d42faf4bd4de1e23",
    "womtool-85.jar": "53e0d6201933a5c335437dcafd62625e9f241995d450dfd1b5c0ca37a834f89b",
}
CONFIG = '''include required(classpath("application"))
backend.default = "WARP"
docker.hash-lookup.enabled = false
backend.providers.WARP {
 actor-factory = "cromwell.backend.impl.sfs.config.ConfigBackendLifecycleActorFactory"
 config {
  include required(classpath("reference_local_provider_config.inc.conf"))
  concurrent-job-limit = 2
  filesystems.local.localization = ["hard-link", "copy"]
  submit-docker = """exec python3 "INSTALL/original_guest.py" "${docker}" "${cwd}" "${docker_cwd}" "${docker_script}" "${job_shell}" """
 }
}
'''


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix",type=Path,required=True)
    ap.add_argument("--support",type=Path,required=True,help="PRoot support prefix containing usr/bin/proot and usr/lib/x86_64-linux-gnu")
    ap.add_argument("--engines-dir",type=Path,help="Optional previously downloaded original release JARs")
    a=ap.parse_args()
    pre=a.prefix.resolve();support=a.support.resolve(strict=True)
    if not (support/"usr/bin/proot").is_file():raise ValueError("Install PRoot and specify its support root")
    imgs=pre/"oci-v1"
    package=json.loads((imgs/"IMAGES.json").read_text())
    if len(package)!=6:raise ValueError("Materialize and verify the six pinned original task images with original_images.py")
    engine=pre/"engines/85";engine.mkdir(parents=True,exist_ok=True)
    for name, expected in ENGINES.items():
        path=engine/name
        if not path.exists():
            dst=engine/(name+".part")
            with dst.open("xb") as out:
                stream=(a.engines_dir/name).open("rb") if a.engines_dir else urllib.request.urlopen("https://github.com/broadinstitute/cromwell/releases/download/85/"+name,timeout=120)
                with stream as src:shutil.copyfileobj(src,out,1024**2)
            with dst.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==expected
            dst.rename(path)
        with path.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==expected
    be=pre/"backend-v1";be.mkdir(exist_ok=True)
    if any(x in str(be) for x in ('"',"$","\n")):raise ValueError("Invalid HOCON runtime path")
    files={"original_guest.py":Path(__file__).with_name("original_guest.py").read_bytes(),
           "backend.json":json.dumps(dict(images=str(imgs),support=str(support))).encode(),
           "backend.conf":CONFIG.replace("INSTALL",str(be)).encode()}
    for name,raw in files.items():
        target=be/name
        if target.exists():
            if target.read_bytes()!=raw:raise ValueError("Existing backend differs: "+name)
        else:target.write_bytes(raw)
    print(be/"backend.conf")


if __name__=="__main__":main()
