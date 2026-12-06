"""Install the pinned original WashU browser for noncommercial use on Linux x86-64."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import venv
import urllib.request

from original_deploy import digest, install

NODE_SHA = "874463523f26ed528634580247f403d200ba17a31adf2de98a7b124c6eb33d87"
PACKAGES = ["playwright==1.55.0", "greenlet==3.5.6", "pyee==13.0.1", "typing_extensions==4.16.0"]

def checked_extract(archive, expected, target, frontend_only=False):
    if digest(archive) != expected:
        raise ValueError("Archive checksum differs for " + archive.name)
    with tarfile.open(archive) as tf:
        members = tf.getmembers()
        if frontend_only:
            members = [m for m in members if len(Path(m.name).parts)>1 and Path(m.name).parts[1] in {"frontend","LICENSE.txt"}]
        tf.extractall(target,members=members,filter="data")

def run(args):
    work = args.work.resolve()
    prefix = args.prefix.resolve()
    work.mkdir(parents=True,exist_ok=False)
    prefix.mkdir(parents=True,exist_ok=False)
    lock=json.loads(args.release.read_text())
    checked_extract(args.source_archive,lock["source_archive_sha256"],work/"source",True)
    checked_extract(args.node_archive,NODE_SHA,work)
    f = work/"source"/("eg-react-"+lock["source_commit"])/"frontend"
    node = work/"node-v16.20.2-linux-x64"/"bin"
    helper = Path(__file__).resolve().parent
    env = dict(os.environ,PATH=str(node)+os.pathsep+os.environ["PATH"],CI="false",GENERATE_SOURCEMAP="false",
               TSC_COMPILE_ON_ERROR="true",DISABLE_ESLINT_PLUGIN="true",NODE_OPTIONS="--max-old-space-size=8192",
               WASHU_COMPILER=str(work/"compiler"),npm_config_cache=str(work/"npm-cache"))
    def npm(directory, *arguments):
        subprocess.run([str(node/"npm"),*arguments],cwd=directory,env=env,check=True)
    compiler=work/"compiler"
    compiler.mkdir()
    compiler_lock=helper/"original_compiler-lock.json"
    shutil.copyfile(compiler_lock,compiler/"package-lock.json")
    dependencies=json.loads(compiler_lock.read_text())["packages"][""]["dependencies"]
    (compiler/"package.json").write_text(json.dumps({"dependencies":dependencies}))
    npm(compiler,"ci","--no-audit","--no-fund","--ignore-scripts")
    npm(f,"ci","--legacy-peer-deps","--no-audit","--no-fund","--ignore-scripts")
    # Both loaders must instantiate plugins from the same CRA Webpack 5 installation.
    own=compiler/"node_modules"/"webpack"
    own.rename(own.with_name("webpack-5.79.0-original-copy"))
    own.symlink_to(f/"node_modules/react-scripts/node_modules/webpack",target_is_directory=True)
    shutil.copyfile(helper/"original_compiler.cjs",f/"compatibility.cjs")
    npm(f,"run","build","--","--config-overrides","./compatibility.cjs")
    install(f,prefix,lock)
    # Some distributions ship venv without ensurepip. Bootstrap the verified pure-Python pip wheel.
    venv.EnvBuilder(with_pip=False).create(prefix/"python")
    py=prefix/"python/bin/python"
    wheel=work/"pip-24.3.1-py3-none-any.whl"
    with urllib.request.urlopen("https://pypi.org/pypi/pip/24.3.1/json") as info:
        files=json.load(info)["urls"]
    package=next(v for v in files if v["filename"]==wheel.name)
    with urllib.request.urlopen(package["url"]) as src, wheel.open("xb") as out:
        shutil.copyfileobj(src,out)
    if digest(wheel)!="3790624780082365f47549d032f3770eeb2b1e8bd1f7b2e02dace1afa361b4ed":
        raise ValueError("Unexpected pip bootstrap wheel")
    bootstrap="import sys,runpy; sys.path.insert(0,sys.argv[1]); sys.argv=['pip','install','--no-index',sys.argv[1]]; runpy.run_module('pip',run_name='__main__')"
    subprocess.run([str(py),"-c",bootstrap,str(wheel)],check=True)
    subprocess.run([str(py),"-m","pip","install","--no-cache-dir",*PACKAGES],check=True)
    browser_env=dict(os.environ,PLAYWRIGHT_BROWSERS_PATH=str(prefix/"browsers"))
    subprocess.run([str(py),"-m","playwright","install","--only-shell","chromium"],env=browser_env,check=True)
    print("Installed original WashU 54.0.4 at", prefix)

if __name__=="__main__":
    options=argparse.ArgumentParser(description=__doc__)
    for name in ("source-archive","node-archive","release","work","prefix"):
        options.add_argument("--"+name,required=True,type=Path)
    run(options.parse_args())
