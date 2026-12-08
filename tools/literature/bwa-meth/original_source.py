"""Recover the exact v0.2.2 tutorial and verify the installed program against its Git-tagged source."""
import hashlib,json,tarfile,sys
from pathlib import Path
from original_install import fetch,sha
COMMIT="eb91baf0ebccf7a5b1ef17b6aae3c560a5776829"
def main(work):
    src=work/"src";src.mkdir(exist_ok=True);archive=work/"refs/bwa-meth-source.tar.gz";archive.parent.mkdir(exist_ok=True)
    url=f"https://codeload.github.com/brentp/bwa-meth/tar.gz/{COMMIT}"
    if not archive.exists():fetch(url,archive)
    with tarfile.open(archive) as pkg:
        for obj in pkg:
            if not obj.isfile():continue
            root,name=obj.name.split("/",1);assert root=="bwa-meth-"+COMMIT
            dest=src/name;assert dest.resolve().is_relative_to(src)
            data=pkg.extractfile(obj).read()
            if dest.exists():assert dest.read_bytes()==data
            else:dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
    exe=Path.home()/".local/opt/omicsmatic/bwa-meth/0.2.2/bin/bwameth.py"
    def body(p):return p.read_bytes().split(b"\n",1)[1]
    assert body(exe)==body(src/"bwameth.py")
    package=work/"refs/bwameth-0.2.2-pyh3252c3a_4.tar.bz2"
    with tarfile.open(package) as tgz:assert tgz.extractfile("python-scripts/bwameth.py").read().split(b"\n",1)[1]==body(exe)
    report={"status":"PASS","source":url,"archive_sha256":sha(archive),"source_script_sha256":sha(src/"bwameth.py"),
            "source_bioconda_and_install_script_body_sha256":hashlib.sha256(body(exe)).hexdigest(),
            "release_license_sha256":sha(src/"LICENSE"),"upstream_example_members":{p.name:{"bytes":p.stat().st_size,"sha256":sha(p)} for p in sorted((src/"example").iterdir()) if p.is_file()},
            "identity":"The complete program body matches the original tag, original Bioconda distribution and installed 0.2.2 script after the interpreter line."}
    (work/"ORIGINAL-SOURCE.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
