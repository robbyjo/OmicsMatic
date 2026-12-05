"""Read primary bigWig intervals through libBigWig, and compare every original whole-track WIG row."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys

import pyBigWig


def rows(path):
    kind = None
    with path.open() as data:
        for line in data:
            if line.startswith("#bedGraph section "):
                kind = "bedGraph"
            elif line.startswith(("variableStep ", "fixedStep ")):
                kind, *columns = line.split()
                meta = dict(field.split("=",1) for field in columns)
                chrom = meta["chrom"]
                span = int(meta["span"])
                if kind == "fixedStep":
                    base = int(meta["start"]) - 1
                    step = int(meta["step"])
            elif kind == "bedGraph":
                chrom, start, end, value = line.split()
                yield chrom, int(start), int(end), value
            elif kind == "variableStep":
                pos, value = line.split()
                yield chrom, int(pos)-1, int(pos)-1+span, value
            elif kind == "fixedStep":
                yield chrom, base, base+span, line.strip()
                base += step
            else:
                raise ValueError("WIG data before section header")


def check(bwfile, wig):
    with pyBigWig.open(str(bwfile)) as reader:
        def intervals():
            for chrom in reader.chroms():
                for a,b,val in reader.intervals(chrom) or ():
                    yield chrom, a,b,format(val,"g")
        count = covered = 0
        chroms=set()
        for i,(native,original) in enumerate(itertools.zip_longest(intervals(),rows(wig))):
            if native != original:
                raise ValueError(f"bigWig/WIG difference in {bwfile.name} at record {i}: {native}, {original}")
            count += 1
            covered += native[2]-native[1]
            chroms.add(native[0])
        if covered != reader.header()["nBasesCovered"]:
            raise ValueError("bigWig summary covered bases differed from primary intervals")
    return {"records_matching_all_four_fields":count, "chromosomes":len(chroms), "covered_bases":covered,
            "wig_sha256":hashlib.sha256(wig.read_bytes()).hexdigest()}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    work=p.parse_args().work
    tests={"heart": "references/ENCFF648CMZ.bigWig"}
    for fmt in ("bedGraph","variableStep","fixedStep"):
        for compression in ("z","plain"):
            tests[fmt+"-"+compression]=f"formats/{fmt}-{compression}.bw"
    result={name:check(work/path,work/"original"/(name+"-whole-v479.wig")) for name,path in tests.items()}
    receipt={"reader":"pyBigWig", "reader_version":pyBigWig.__version__, "python":sys.version.split()[0],
             "independently_compared":"chromosome, 0-based start, exclusive end and C %g-rendered primary float for every row",
             "comparisons":result}
    (work/"INDEPENDENT-SIGNALS.json").write_text(json.dumps(receipt,indent=2)+"\n")
