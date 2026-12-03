"""Install a pinned historical featureCounts executable on Linux x86_64."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

def sha(path):
    with path.open("rb") as stream:
        h=hashlib.sha256()
        for chunk in iter(lambda:stream.read(1<<20),b""):
            h.update(chunk)
    return h.hexdigest()

def install(args,releases):
    if not args.allow_install:
        raise PermissionError("Installation requires --allow-install.")
    if (platform.system(),platform.machine())!=("Linux","x86_64"):
        raise OSError("Use a permitted Linux x86_64 host for the pinned historical release.")
    release=releases[args.edition]
    args.home.parent.mkdir(parents=True,exist_ok=True)
    if args.home.exists() or args.home.is_symlink():
        raise ValueError("Select a new --home directory.")
    with tempfile.TemporaryDirectory(dir=args.home.parent) as tmp:
        work=Path(tmp)
        archive=args.archive
        if archive is None:
            archive=work/"download"
            with urllib.request.urlopen(release["url"],timeout=120) as src,archive.open("xb") as dst:
                shutil.copyfileobj(src,dst)
        if sha(archive)!=release["archive_sha256"]:
            raise ValueError("Archive checksum differs. Obtain the pinned release listed in releases.json.")
        binary=work/"featureCounts"
        with tarfile.open(archive) as tar:
            member=tar.getmember(release["member"])
            if not member.isfile():
                raise ValueError("Expected a regular upstream executable.")
            with tar.extractfile(member) as src,binary.open("xb") as dst:
                shutil.copyfileobj(src,dst)
        if sha(binary)!=release["binary_sha256"]:
            raise ValueError("Executable checksum differs.")
        binary.chmod(0o700)
        probe=subprocess.run([str(binary.resolve()),"-v"],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=30)
        if probe.returncode or probe.stdout.strip()!=release["banner"]:
            raise ValueError("Executable did not report the expected version.")
        args.home.mkdir(mode=0o700)
        try:
            (args.home/"bin").mkdir(mode=0o700)
            binary.rename(args.home/"bin/featureCounts")
        except OSError:
            if (args.home/"bin").exists():
                (args.home/"bin").rmdir()
            args.home.rmdir()
            raise
    return release

def main():
    releases=json.loads(Path(__file__).with_name("releases.json").read_text())
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--edition",choices=releases,required=True)
    p.add_argument("--home",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True)
    p.add_argument("--archive",type=Path)
    p.add_argument("--allow-install",action="store_true")
    args=p.parse_args()
    args.report.mkdir(mode=0o700,parents=True,exist_ok=False)
    details=dict(edition=args.edition)
    try:
        details.update(install(args,releases))
        code=0
        message="Run feature-counts --method count --edition "+args.edition+" --home "+str(args.home.resolve())
    except (OSError,subprocess.SubprocessError) as e:
        code=3;message=str(e)+" Skip the analysis until the pinned executable is available."
    except (ValueError,KeyError,tarfile.TarError) as e:
        code=2;message=str(e)+" Check the release and paths. Retry with a new report directory."
    status={0:"installed",2:"failed",3:"skipped-dependency-unavailable"}[code]
    details.update(status=status,exit=code)
    (args.report/"installation.json").write_text(json.dumps(details,indent=2)+"\n")
    (args.report/"WARNINGS.md").write_text("# Subread installation "+status+"\n\n"+message+"\n")
    print(status.upper()+". "+message+" See "+str(args.report/"WARNINGS.md"),file=sys.stderr)
    return code

if __name__=="__main__":
    sys.exit(main())
