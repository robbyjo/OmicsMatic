"""Verify independent original browser runtime source, actual media engine and installed asset bytes."""
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
from original_deploy import digest

def build(args):
    r=args.runtime
    record=json.loads((r/"runtime.json").read_text())
    assert record["source_archive_sha256"]==digest(args.archive)
    for key,expected in record["required_files"].items():
        if digest(r/key)!=expected:raise ValueError("Changed original installed asset "+key)
    executable=r/"browsers/chromium_headless_shell-1187/chrome-linux/headless_shell"
    versions=subprocess.check_output([str(r/"python/bin/python"),"-m","pip","freeze"],text=True).splitlines()
    source=args.source
    package=json.loads((source/"package.json").read_text())
    deps=json.loads((source/"package-lock.json").read_text())["packages"]
    release=json.loads(args.release.read_text())
    if package["version"]!=release["version"]:raise ValueError("Source version differs")
    selected={p:deps["node_modules/"+p]["version"] for p in ("react","react-dom","hic-straw","react-scripts","worker-loader","node-libs-browser","browserify-zlib")}
    installed=[p for p in r.rglob("*") if p.is_file() and not p.is_symlink()]
    runtime={"status":"PASS","version":record["version"],"source_commit":record["source_commit"],
      "source_archive_sha256":record["source_archive_sha256"],"source_files":release["source_files"],
      "license":"Washington University non-commercial software license. The separately installed runtime retains the source notices.",
      "citation":"Li et al., Nucleic Acids Research 47 (2019), W158–W165. DOI 10.1093/nar/gkz348.",
      "upstream_frontend_packages":selected,"node":"16.20.2","npm":"8.19.4",
      "build_tools":{"compiler":"webpack 5.79.0 from the original react-scripts dependency","worker_loader":"3.0.8 build-only compatibility",
                     "compiler_lock_sha256":digest(args.compiler_lock),"compatibility_js_sha256":digest(args.overrides)},
      "chromium":{"version":subprocess.check_output([str(executable),"--version"],text=True).strip(),"revision":1187,"sha256":digest(executable)},
      "python":{"version":subprocess.check_output([str(r/"python/bin/python"),"--version"],text=True).strip(),"packages":versions},
      "required_application_files":len(record["required_files"]),"verified_asset_manifest_sha256":record["asset_identity_sha256"],
      "installed_regular_files":len(installed),"installed_regular_file_bytes":sum(p.stat().st_size for p in installed),
      "runtime_locator":"~/.local/opt/omicsmatic/washu/54.0.4","host_architecture":platform.machine(),
      "preliminary_compiler_results":["The 54.0.4 build-emb target passed a removed query loader key to webpack 5.",
          "The default non-embedded CRA build reported a zlib resolution error without a production manifest.",
          "The original webpack 4 worker plugin failed with the webpack 5 compiler. The separate pinned compiler loads the same upstream browser and Web Worker sources."],
      "normal_entry":"Original React application at /browser/?genome=ASSEMBLY&sessionFile=URL, with optional position. All browser and genomic requests are served from local verified inputs."}
    if args.rebuilt:
        second=json.loads((args.rebuilt/"runtime.json").read_text())
        if record["required_files"]!=second["required_files"]:raise ValueError("Independent installation differs")
        runtime["independent_rebuild"]={"identical_application_files":len(record["required_files"]),
                   "same_chromium_binary":digest(executable)==digest(args.rebuilt/"browsers/chromium_headless_shell-1187/chrome-linux/headless_shell")}
    return runtime

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("runtime","source","archive","release","compiler-lock","overrides","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--rebuilt",type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(build(a),indent=2)+"\n")
