"""Recover the four specific unmodified wild-type human ColabFold result sets using dated ZIP64 ranges."""
import argparse
import gzip
import hashlib
import io
import json
import tarfile
import urllib.request
import zipfile
from pathlib import Path

STUDY = "https://zenodo.org/api/records/16813679"
TARGETS = {"1dk8_A": "Axin-1", "1ef1_D": "Moesin", "1egw_B": "Myocyte-specific enhancer factor 2A",
           "1fcz_A": "Retinoic acid receptor gamma"}


def fetch(url, low=None, high=None):
    headers = {} if low is None else {"Range": f"bytes={low}-{high}"}
    with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=180) as result:
        if low is not None and (result.status != 206 or not result.headers["Content-Range"].startswith(f"bytes {low}-{high}/")):
            raise IOError("Source did not return the requested immutable archive range")
        data = result.read()
        if low is not None and len(data) != high-low+1:
            raise IOError("Incomplete source archive range")
        return data


class OriginalZip(io.RawIOBase):
    def __init__(self, url, size):
        self.url, self.size, self.pos, self.start, self.buffer = url, size, 0, 0, b""

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + offset
        if self.pos < 0:
            raise OSError("Negative archive position")
        return self.pos

    def seekable(self):
        return True

    def prime(self, low, high):
        self.buffer = fetch(self.url, low, high)
        self.start = low

    def read(self, size=-1):
        end = self.size if size<0 else min(self.size, self.pos+size)
        if self.pos >= end:
            return b""
        if self.pos < self.start or end > self.start+len(self.buffer):
            self.prime(self.pos, end-1)
        data = self.buffer[self.pos-self.start:end-self.start]
        self.pos = end
        return data


def collect(out):
    out.mkdir(parents=True,exist_ok=False)
    record=json.loads(fetch(STUDY))
    release, = record["files"]
    raw=OriginalZip(release["links"]["self"],release["size"])
    with zipfile.ZipFile(raw) as archive:
        manifest=[]
        for target,label in TARGETS.items():
            pdb,chain=target.split("_")
            url="https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/"+pdb
            metadata=fetch(url)
            molecule,=[x for x in json.loads(metadata)[pdb] if chain in x["in_chains"] and label in x["molecule_name"]]
            assert not molecule["mutation_flag"] and any(s.get("tax_id")==9606 for s in molecule["source"])
            sub=out/target
            sub.mkdir()
            (sub/"pdbe.json").write_bytes(metadata)
            prefix="ATLAS_v1/"+target+"/"
            entries=[x for x in archive.infolist() if x.filename.startswith(prefix) and
                     (x.filename[len(prefix):] in ("config.json","log.txt",target+".a3m",target+"_predicted_aligned_error_v1.json") or
                      x.filename[len(prefix):].startswith((target+"_unrelaxed_rank_",target+"_scores_rank_")))]
            assert len(entries)==14
            # Group adjacent selected records for efficient public HTTP range access.
            groups=[]
            for entry in sorted(entries,key=lambda x:x.header_offset):
                if not groups or entry.header_offset-groups[-1][-1].header_offset-groups[-1][-1].compress_size>2_000_000:
                    groups.append([])
                groups[-1].append(entry)
            for group in groups:
                raw.prime(group[0].header_offset,min(raw.size-1,group[-1].header_offset+group[-1].compress_size+2048))
                for entry in group:
                    body=archive.read(entry)  # also validates original member CRC32 and uncompressed size
                    (sub/Path(entry.filename).name).write_bytes(body)
                    manifest.append(dict(member=entry.filename,bytes=len(body),crc32=f"{entry.CRC:08x}",
                                         sha256=hashlib.sha256(body).hexdigest()))
    info=dict(record=STUDY,archive=release["key"],archive_bytes=release["size"],
              original_published_checksum=release["checksum"],members=sorted(manifest,key=lambda x:x["member"]))
    (out/"members.json").write_text(json.dumps(info,indent=2)+"\n")
    pack(out)


def pack(out):
    with (out.parent/"human-scores.tar.gz").open("wb") as stream:
        with gzip.GzipFile(fileobj=stream,filename="",mode="wb",mtime=0) as compressed:
            with tarfile.open(fileobj=compressed,mode="w|") as tar:
                for path in sorted(p for p in out.rglob("*") if p.is_file()):
                    body=path.read_bytes()
                    info=tarfile.TarInfo("human-scores/"+path.relative_to(out).as_posix())
                    info.size=len(body)
                    tar.addfile(info,io.BytesIO(body))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    collect(parser.parse_args().out)
