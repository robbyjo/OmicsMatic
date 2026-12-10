# SPDX-License-Identifier: GPL-3.0-or-later
"""Invoke the unmodified 1.0.0 tools with validated inputs and inspect their actual products."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

RELEASE="1.0.0"
PIN="0c9571f6fd50cb31482c90e407e6f0b95843b028"
OFFICIAL={"ataqv":"a22e4e93ad85af25840fcb2984e2a89da0535f7cf261cc1ef1d5fab4ad1d486c",
          "mkarv":"e00572da3c7106470556927e5c1bdcf15f5242298701956fff17ae0acff253f1"}


class Unavailable(Exception):
    pass


def require(ok,message):
    if not ok:
        raise ValueError(message)


def sha(path):
    digest=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            digest.update(block)
    return digest.hexdigest()


def executable(args,tool):
    candidate=args.bin_dir/tool if args.bin_dir else shutil.which(tool)
    if not candidate or not Path(candidate).is_file():
        raise Unavailable(f"Missing original {tool}. Supply --bin-dir containing the 1.0.0 distribution.")
    path=Path(candidate).resolve()
    if tool=="ataqv":
        if platform.system()!="Linux":
            raise Unavailable("The qualified original ataqv binary requires Linux. Run on the authorized Linux host.")
        cmd=[str(path)]
    else:
        cmd=[sys.executable,str(path)]
        templates=path.parent.parent/"share/ataqv/web"
        if not (templates/"index.html").is_file() and not (path.parent.parent/"web/index.html").is_file():
            raise Unavailable("Missing original mkarv web templates. Restore the full 1.0.0 release including share/ataqv/web.")
    try:
        probe=subprocess.run(cmd+["--version"],capture_output=True,text=True)
    except OSError as exc:
        raise Unavailable(f"Cannot start {tool}: {exc}") from exc
    # The official 1.0.0 C++ binary prints the bare version and returns 1 on this informational option.
    version_status=(probe.returncode==0 or (tool=="ataqv" and probe.returncode==1 and not probe.stderr.strip()))
    if not version_status or probe.stdout.strip()!=RELEASE:
        raise Unavailable(f"Expected {tool} version {RELEASE}; observed {(probe.stdout or probe.stderr).strip()[-240:]!r}.")
    return cmd,{"tool":tool,"version":RELEASE,"upstream_revision":PIN,"executable_sha256":sha(path),
                "official_linux_release_bytes":sha(path)==OFFICIAL[tool],"version_probe_exit":probe.returncode}


def invoke(cmd):
    log=Path("original.log")
    with log.open("w",encoding="utf8") as stream:
        result=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT)
    if result.returncode:
        with log.open(encoding="utf8",errors="replace") as stream:
            lines=[line.strip() for line in stream if line.strip()]
        raise ValueError(f"Original command returned {result.returncode}. "+" ".join(lines[-4:])[-900:])


def read_json(path):
    with path.open("rb") as f:
        compressed=f.read(2)==b"\x1f\x8b"
    opener=gzip.open if compressed else open
    with opener(path,"rt",encoding="utf8") as f:
        return json.load(f)


def records(path):
    rows=read_json(path)
    require(isinstance(rows,list) and rows,f"{path.name}: expected a nonempty original metrics array")
    for row in rows:
        require(isinstance(row,dict) and row.get("ataqv_version")==RELEASE and isinstance(row.get("metrics"),dict),
                f"{path.name}: supply original ataqv 1.0.0 metrics.json records; viewer data exports use another schema")
        require(isinstance(row["metrics"].get("name"),str) and row["metrics"]["name"].strip(),f"Missing metrics name in {path.name}")
    return rows


def qc(a,cmd,record):
    if not a.autosomes:
        require(a.organism in ("human","mouse","fly","rat","worm","yeast"),"Supply --autosomes for a custom organism")
    with gzip.open(a.bam,"rb") as f:
        require(f.read(4)==b"BAM\x01","Expected a BAM alignment file")
    paths=[a.bam]+[p for p in (a.peaks,a.tss,a.autosomes) if p]+a.exclude
    if a.tss:
        candidates=[Path(str(a.bam)+".bai"),a.bam.with_suffix(".bai"),Path(str(a.bam)+".csi"),a.bam.with_suffix(".csi")]
        index=next((p for p in candidates if p.is_file()),None)
        if index is None:
            raise Unavailable("TSS enrichment requires an indexed, coordinate-sorted BAM. Run samtools index on this BAM and retry.")
        paths.append(index)
    hashes={str(p):sha(p) for p in paths}
    flags=["--threads",str(a.threads),"--tss-extension",str(a.tss_extension),"--metrics-file","metrics.json"]
    for flag,value in [("--peak-file",a.peaks),("--tss-file",a.tss),("--autosomal-reference-file",a.autosomes),
                       ("--mitochondrial-reference-name",a.mitochondrion),("--name",a.name),("--description",a.description)]:
        if value is not None:flags.extend([flag,str(value)])
    if a.ignore_read_groups:flags.append("--ignore-read-groups")
    for path in a.exclude:flags.extend(["--excluded-region-file",str(path)])
    flags.extend([a.organism,str(a.bam)])
    invoke(cmd+flags)
    data=records(Path("metrics.json"))
    notices=[]
    if not a.peaks:notices.append("No peak file was supplied. The derived HQAA fraction in peaks is unavailable.")
    if not a.tss:notices.append("No TSS file was supplied. The original 1.0.0 JSON uses a zero sentinel; summary.tsv marks TSS enrichment unavailable.")
    if a.tss and len(data)>1:
        notices.append("Original 1.0.0 uses the combined TSS enrichment across read groups. For group-specific estimates, run individual coordinate-sorted, indexed BAMs.")
    fields=["name","organism","total_reads","hqaa","hqaa_in_peaks","hqaa_overlapping_peaks_percent","fraction_hqaa_in_peaks","tss_enrichment"]
    with Path("summary.tsv").open("w",encoding="utf8",newline="") as f:
        tab=csv.writer(f,delimiter="\t",lineterminator="\n");tab.writerow(fields)
        for row in data:
            m=row["metrics"]
            for key in ("total_reads","hqaa","hqaa_in_peaks"):
                require(type(m.get(key)) is int and m[key]>=0,f"Invalid original {key}")
            require(m["total_reads"]>=m["hqaa"],"HQAA exceeds total original alignments")
            if m["total_reads"]==0:notices.append(f"{m['name']}: original reports zero alignment records.")
            if not m["hqaa"]:notices.append(f"{m['name']}: no high-quality autosomal alignments; the HQAA-denominator fraction is undefined.")
            if a.peaks and not m.get("total_peaks"):
                notices.append(f"{m['name']}: no eligible peaks remained. Check assembly, autosomes and exclusions.")
            tss=m.get("tss_enrichment")
            if a.tss and not m.get("tss_coverage"):
                tss=None
            if a.tss and (tss is None or not math.isfinite(tss)):
                notices.append(f"{m['name']}: original TSS enrichment is undefined. Check flanking coverage, assembly and reference names.")
            values=[m["name"],m.get("organism"),m["total_reads"],m["hqaa"],m["hqaa_in_peaks"],m.get("hqaa_overlapping_peaks_percent"),
                    m["hqaa_in_peaks"]/m["hqaa"] if a.peaks and m["hqaa"] else None,tss if a.tss else None]
            tab.writerow(["NA" if v is None else v for v in values])
    check_unchanged(hashes)
    record.update(input_sha256=hashes,arguments=flags,metrics_records=len(data),summary_fraction_denominator="hqaa")
    return notices


def check_unchanged(hashes):
    for p,digest in hashes.items():
        require(sha(Path(p))==digest,f"Input changed during analysis: {p}")

def report(a,cmd,record):
    expected={}
    hashes={}
    for path in a.metrics:
        hashes[str(path)]=sha(path)
        for row in records(path):
            m=row["metrics"]
            name=m["name"]
            require(name not in expected,f"Duplicate metrics name {name!r}. Give each input dataset or read group a unique name before combining reports.")
            # mkarv uses the unmodified sample name as a filename.
            require(name.strip()==name and name not in (".","..") and not any(c in name for c in "/\\:") and
                    all(ord(c)>=32 for c in name),f"Metrics name cannot be safely used as a report filename: {name!r}")
            expected[name]=m.get("total_reads"),m.get("hqaa")
    viewer=Path("viewer")
    flags=["--concurrency",str(a.threads),"--maximum-fragment-length",str(a.maximum_fragment_length)]
    if a.description is not None:flags.extend(["--description",a.description])
    flags.extend([str(viewer),*(str(p) for p in a.metrics)])
    invoke(cmd+flags)
    config=viewer/"js/configuration.js"
    require((viewer/"index.html").is_file() and config.is_file(),"Original mkarv omitted the viewer HTML or configuration")
    script=config.read_text(encoding="utf8").strip()
    require(script.startswith("ataqv.configure(") and script.endswith(");"),"Original viewer configuration is incomplete")
    rendered=json.loads(script[len("ataqv.configure("):-2])
    require(set(rendered["metrics"])==set(expected),"Original viewer omitted metrics records")
    for name,counts in expected.items():
        summary=rendered["metrics"][name]
        rel="data/"+name+".json.gz"
        require(summary.get("metrics_url")==rel,f"Original viewer link is missing for {name}")
        data=read_json(viewer/rel)
        require(isinstance(data,list) and len(data)==1 and data[0]["name"]==name,f"Invalid viewer dataset for {name}")
        for m in (summary,data[0]):
            require((m["total_reads"],m["hqaa"])==counts,f"Original viewer counts changed for {name}")
    check_unchanged(hashes)
    record.update(input_sha256=hashes,arguments=flags,metric_names=sorted(expected),report="viewer/index.html")
    return []


def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="op",required=True)
    q=sub.add_parser("qc")
    q.add_argument("--bam",type=Path,required=True)
    q.add_argument("--exclude",type=Path,action="append",default=[])
    for key in ("peaks","tss","autosomes"):q.add_argument("--"+key,type=Path)
    for key in ("name","organism","mitochondrion"):q.add_argument("--"+key)
    q.add_argument("--ignore-read-groups",action="store_true")
    q.add_argument("--tss-extension",type=int,required=True)
    r=sub.add_parser("report")
    r.add_argument("--metrics",type=Path,action="append",required=True)
    r.add_argument("--maximum-fragment-length",type=int,required=True)
    for parser in (q,r):
        parser.add_argument("--bin-dir",type=Path)
        parser.add_argument("--threads",type=int,required=True)
        parser.add_argument("--description")
    a=p.parse_args()
    tool="ataqv" if a.op=="qc" else "mkarv"
    cmd,provenance=executable(a,tool)
    notices=(qc if a.op=="qc" else report)(a,cmd,provenance)
    Path("source.json").write_text(json.dumps(provenance,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
    if notices:Path("upstream-warnings.txt").write_text("\n".join(notices)+"\n",encoding="utf8")


if __name__=="__main__":
    try:main()
    except Unavailable as exc:
        print(f"Original ataqv unavailable. {exc}",file=sys.stderr);sys.exit(3)
    except Exception as exc:
        print(f"Original ataqv analysis failed. {exc}",file=sys.stderr);sys.exit(2)
