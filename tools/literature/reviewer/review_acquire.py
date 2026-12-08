"""Recover the released method-paper figures in a private review directory and copy HG002 controls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
from shutil import copyfile
from subprocess import check_output
from tarfile import open as open_tar
from urllib.request import urlopen

COMMIT = "6902c07af6bc8b3501fb48e298edc767941a5199"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9367089.1/"
OBJECTS = {
    "PMC9367089.1.xml":"cb738bda2751f5b3ee9b395328bc20fc04d6e8afe7355ad888a7689adfbb921b",
    "13073_2022_1085_MOESM1_ESM.docx":"6aee31f34497d4abfd47ef803c7e6015d581ca80d989910a9a30816c2287d7d5",
    "13073_2022_1085_MOESM2_ESM.xlsx":"97e24d7007826173ce4492b97a9a4d067d772f7f85a9ae4630ea827c3b73d05c",
    "13073_2022_1085_MOESM4_ESM.pdf":"4321c78813dd15c31a46764a1c8b257c882aeeb42637a4ddb0165ee43e8a9786",
    "13073_2022_1085_MOESM5_ESM.pdf":"469fd19f86e95f8bae57fac6aafbdccbe0db9fa745cafc9fa287ad1e32f5532d",
    "StrPileups-6902c07.tar.gz":"1350e1e4fad9911913c7000d70de0ad650f5ab1bf946b8b3836a75c104c95105"}

def acquire(root, original):
    os.umask(0o077)
    refs=root/"refs";refs.mkdir(parents=True,exist_ok=True)
    for name,digest in OBJECTS.items():
        target=refs/name
        if not target.exists():
            url="https://codeload.github.com/broadinstitute/StrPileups/tar.gz/"+COMMIT if name.endswith(".tar.gz") else PMC+name
            data=urlopen(url,timeout=120).read()
            assert hashlib.sha256(data).hexdigest()==digest
            target.write_bytes(data)
        assert hashlib.sha256(target.read_bytes()).hexdigest()==digest
    with open_tar(refs/"StrPileups-6902c07.tar.gz") as archive:
        for item in archive:
            name=item.name.removeprefix("StrPileups-"+COMMIT+"/")
            if name=="Table-S1.tsv": target=refs/"author-table.tsv"
            elif re.fullmatch(r"images/(GE_case[0-9]+)/(?:\1\.svg|flipbook_metadata\.json)",name):
                target=root/"published"/name.removeprefix("images/")
            else:continue
            target.parent.mkdir(parents=True,exist_ok=True)
            data=archive.extractfile(item).read()
            if target.exists():assert target.read_bytes()==data
            else:target.write_bytes(data)
    if original is None:return
    q=root/"hg002/truth";q.mkdir(parents=True,exist_ok=True)
    for name in ("catalog.json","truth-repeat.vcf.rows","truth-tier1.bed.rows"):
        copyfile(original/"inputs/human"/name,q/name)
    flanks=[]
    for locus in json.loads((q/"catalog.json").read_text()):
        reg=locus["ReferenceRegion"]
        if isinstance(reg,str) and "Repeat" in str(locus["VariantType"]):
            c,a,b=re.split("[:-]",reg)
            flanks.append(check_output(["samtools","faidx",str(original/"references/genome.fa"),
                              f"{c}:{int(a)-19}-{int(b)+20}"],text=True))
    (q/"region-flanks.fa").write_text("".join(flanks))
    for s in ("HG002-seeking","HG002-streaming","HG002-cram","HG002-sex-default-control","HG002-path-750"):
        to=root/"hg002"/s;to.mkdir(parents=True,exist_ok=True)
        for f in (original/"direct"/s).glob("plot.*"):
            if f.is_file():copyfile(f,to/f.name)
        copyfile(original/"inputs/direct"/s.removesuffix("-750")/"genotypes.json",to/"genotypes.json")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--original",type=Path)
    a=p.parse_args();acquire(a.root,a.original)
