"""Stream the public GEFOS forearm BMD GWAS, validating gzip CRC and recording source digests."""
import argparse
import gzip
import hashlib
import io
import json
import urllib.request
from pathlib import Path

URL = ("https://www.nhlbi.nih.gov/grasp/downloads/FullResults/2015/2015_Zheng/"
       "GEFOS_Zheng_fa2stu.MAF0_.005.pos_.out_.gz")


class Source(io.RawIOBase):
    def __init__(self, source):
        self.source, self.size, self.sha = source, 0, hashlib.sha256()

    def readable(self):
        return True

    def readinto(self, buffer):
        data = self.source.read(len(buffer))
        self.sha.update(data)
        self.size += len(data)
        buffer[:len(data)] = data
        return len(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = 0
    selected = []
    with urllib.request.urlopen(URL, timeout=180) as response:
        raw = Source(response)
        with io.BufferedReader(raw, buffer_size=1024*1024) as buf, gzip.GzipFile(fileobj=buf) as gz:
            header = next(gz)
            labels = header.decode().split()
            p_index, eaf_index = labels.index("p-value"), labels.index("eaf")
            for line in gz:
                rows += 1
                fields = line.split(maxsplit=13)
                p = float(fields[p_index])
                f = float(fields[eaf_index])
                if p < 5e-8 and min(f,1-f) > 0.01:
                    selected.append(line)
    if raw.size != 515262096:
        raise ValueError(f"Incomplete or changed upstream release ({raw.size} compressed bytes)")
    args.output.write_bytes(header + b"".join(selected))
    meta = {"url":URL,"source_bytes":raw.size,"source_sha256":raw.sha.hexdigest(),
            "source_rows":rows,"selected_rows":len(selected),
            "subset_sha256":hashlib.sha256(args.output.read_bytes()).hexdigest()}
    args.output.with_suffix(".json").write_text(json.dumps(meta,indent=2) + "\n")


if __name__ == "__main__":
    main()
