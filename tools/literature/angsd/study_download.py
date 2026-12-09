"""Fetch one published Shimao human BAM from the open archive with range and complete MD5 verification."""
import argparse,concurrent.futures,hashlib,json,os,shutil,time
from pathlib import Path
RUN="HRR1941575"
BASE="https://download.cncb.ac.cn/gsa-human/HRA008688/"
def sha(path,method):
    with path.open("rb") as f:return hashlib.file_digest(f,method).hexdigest()
def verified(path, size, expected_md5):
    if not path.exists():
        return False
    if path.is_symlink() or not path.is_file() or path.stat().st_size > size:
        raise ValueError("Unexpected file at the study BAM output path")
    if path.stat().st_size < size:
        return False
    if sha(path, "md5") != expected_md5:
        raise ValueError("Complete BAM does not match the original archive MD5")
    return True


def publish_bam(path, chunks, spans, size, expected_md5):
    if verified(path, size, expected_md5):
        return
    assembly = path.with_suffix(".bam.assembling")
    if assembly.is_symlink():
        raise ValueError("Unexpected symlink at the private assembly path")
    with os.fdopen(os.open(assembly, os.O_CREAT | os.O_TRUNC | os.O_WRONLY, 0o600), "wb") as out:
        for start, end in spans:
            piece = chunks / f"{start}.part"
            if piece.stat().st_size != end - start + 1:
                raise ValueError("Incomplete archive range during assembly")
            with piece.open("rb") as src:
                shutil.copyfileobj(src, out, 1 << 20)
        out.flush()
        os.fsync(out.fileno())
    if not verified(assembly, size, expected_md5):
        raise ValueError("Incomplete merged study input")
    # A prior downloader wrote directly to the final path. Replace such an
    # interrupted file only after checking its entire prefix against the archive.
    if path.exists():
        with path.open("rb") as old, assembly.open("rb") as complete:
            while previous := old.read(1 << 20):
                if previous != complete.read(len(previous)):
                    raise ValueError("Existing partial BAM differs from the verified input")
    os.replace(assembly, path)


def main(root):
    folder = root / "high-coverage"
    folder.mkdir(mode=0o700, exist_ok=True)
    with (folder / ".download.lock").open("a+b") as lock:
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise RuntimeError("Another study downloader holds the output lock") from exc
        download(root)


def download(root):
    out=root/"high-coverage";out.mkdir(mode=0o700,exist_ok=True)
    meta=json.loads((root/"prior/prefixes/P071"/(RUN+".json")).read_bytes());url=meta["source"]["source"];assert url==BASE+RUN+"/"+RUN+".bam"
    size=int(meta["source"]["content_range"].split("/")[-1]);assert size==1153762057
    manifest=(root/"ref/p071-md5sum.txt").read_bytes()
    assert hashlib.sha256(manifest).hexdigest()=="aeba346bbdefe01baf25ee54f4a036d49143d5517b2b8dc5ab3ca03a77e843a6"
    md5=next(row.split()[0].decode() for row in manifest.splitlines() if row.split()[-1].decode().endswith("/"+RUN+".bam"))
    chunks=out/"download";chunks.mkdir(exist_ok=True);step=8<<20
    def get(rg):
        a,b=rg;p=chunks/f"{a}.part";size_range=b-a+1
        if p.exists() and p.stat().st_size==size_range:return
        for trial in range(12):
            saved=p.stat().st_size if p.exists() else 0
            if saved==size_range:return
            if saved>size_range:raise ValueError("Existing partial exceeds its declared byte range")
            start=a+saved
            try:
                with requests.get(url,headers={"Range":f"bytes={start}-{b}","Accept-Encoding":"identity"},stream=True,timeout=(10,70)) as r:
                    assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {start}-{b}/{size}"
                    with p.open("ab") as f:
                        for buf in r.iter_content(1<<18):f.write(buf)
                if p.stat().st_size==size_range:return
            except (requests.RequestException,AssertionError):pass
            time.sleep(min(1+trial,5))
        raise RuntimeError(f"Public archive range unavailable: {a}-{b}")
    spans=[(i,min(i+step,size)-1) for i in range(0,size,step)]
    p=out/(RUN+".bam")
    if not verified(p,size,md5):
        import requests
        with concurrent.futures.ThreadPoolExecutor(6) as ex:
            futures=[ex.submit(get,s) for s in spans];errors=[]
            for f in concurrent.futures.as_completed(futures):
                try:f.result()
                except RuntimeError as e:errors.append(str(e))
            if errors:raise RuntimeError(f"{len(errors)}/{len(spans)} public ranges unavailable")
        publish_bam(p,chunks,spans,size,md5)
    receipt=out/"download.json"
    pending=out/".download.json.tmp"
    record=dict(status="PASS",run=RUN,bytes=size,archive_md5=md5,sha256=sha(p,"sha256"),source=url)
    encoded=(json.dumps(record,indent=2)+"\n").encode("utf-8")
    if not receipt.exists() or receipt.read_bytes()!=encoded:
        pending.write_bytes(encoded)
        os.replace(pending,receipt)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);main(p.parse_args().root)
