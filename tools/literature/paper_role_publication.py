"""Publish a source-reviewed family against a frozen catalog commit."""
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from ascat_catalog import checksums, verify_sums


def require(ok,message):
    if not ok:raise ValueError(message)


def add_paper_rows(markdown, name, roles):
    sections=re.split(r"(?m)(?=^## P\d{3}:)",markdown)
    seen=set()
    for i,section in enumerate(sections):
        pid=section[3:7]
        if pid not in roles:continue
        r=roles[pid]
        row=f'| {name} | {r["use_summary"]} | {r["primary"]["section"]} |'
        section,count=re.subn(r"(?m)^\| "+re.escape(name)+r" \|[^\r\n]*",lambda _:row,section)
        if count==0:
            anchor=re.search(r"(?m)^\| --- \| --- \| --- \|\r?$",section)
            require(anchor is not None,"Missing table: "+pid)
            section=section[:anchor.end()]+"\n"+row+section[anchor.end():]
        require(count<=1,"Duplicate tool row: "+pid)
        seen.add(pid)
        sections[i]=section
    require(seen==roles.keys(),"Missing paper sections")
    return "".join(sections)


def update_outputs(root,data,checksum_file,before,after,apply):
    def raw(n):return (root/n).read_bytes() if (root/n).exists() else None
    if apply:
        for n,v in after.items():require(raw(n) in (v,before.get(n)),"Concurrent change: "+n)
        verify_sums(root,{n:v for n,v in checksums(before[checksum_file]).items() if data+"/"+n not in after})
        for n,v in after.items():
            if raw(n)==v:continue
            with TemporaryDirectory(dir=(root/n).parent) as directory:
                f=Path(directory)/"candidate"
                f.write_bytes(v)
                require(raw(n)==before.get(n),"Concurrent edit: "+n)
                os.replace(f,root/n)
    require(all(raw(n)==v for n,v in after.items()),"Catalog differs from reviewed transition")
    verify_sums(root,checksums(after[checksum_file]))
