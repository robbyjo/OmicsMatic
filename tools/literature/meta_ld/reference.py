#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the public P200 window union for ancestry-weighted LD checks."""
import argparse
import collections
import concurrent.futures
import csv
import gzip
import io
import json
from pathlib import Path
import runpy
import sys
import urllib.error

REGIONS = [(6,133184618), (6,133394072), (6,133289345),
           (8,71007227), (8,71583477), (10,93191324)]
BANKS = ["ukb","aou","mvp","bbj","finn"]
RADIUS = 500000


def scan(work, ops, source=None):
    url = ops["GWAS"]
    size, chunk = 543999930, 2 << 20
    if source is None:
        ranges = [(i,min(size,i+chunk)-1) for i in range(0,size,chunk)]
        with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
            raw = b"".join(pool.map(lambda r: ops["fetch"](url,r), ranges))
    else:
        raw = source.read_bytes()
    checksum = ops["sha"](raw)
    assert checksum == "e8e9f71f4ef732b5047839782873b88c347703786747fcd99a8456e44adc5120"
    windows = collections.defaultdict(list)
    for chrom,pos in REGIONS:
        windows[str(chrom).encode()].append((pos-RADIUS,pos+RADIUS))
    selected = []
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as data:
        header = data.readline().decode().strip().split("\t")
        assert header[:6] == ["chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error"]
        assert header[14:] == [s+"_n" for s in BANKS]
        for total,line in enumerate(data,1):
            chrom,loc,rest = line.split(b"\t",2)
            if chrom not in windows:
                continue
            pos = int(loc)
            if any(left <= pos <= right for left,right in windows[chrom]):
                fields = line.decode().rstrip("\r\n").split("\t")
                assert len(fields) == len(header)
                selected.append(fields)
    assert total == 13423260
    selected.sort(key=lambda row:(int(row[0]),int(row[1]),row[2],row[3]))
    ops["tsv"](work/"regions.tsv",header,selected)
    return dict(source=url,bytes=len(raw),sha256=checksum,total=total,selected=len(selected))


def reference(work, ops):
    # Same VCF release as the clump checks. Keep ambiguous indels for review.
    raw = ops["fetch"](ops["POP"])
    assert ops["sha"](raw) == "4e164b717433fc9bfc16e29b20e5b4659b4216185b3275322d421fe3d323c132"
    pop = {r["SampleID"]:r["Superpopulation"] for r in csv.DictReader(raw.decode().splitlines(),delimiter=" ")}
    names = [k for k,v in pop.items() if v in ("EUR","EAS","AMR")]
    assert collections.Counter(pop[k] for k in names) == {"EUR":633,"EAS":585,"AMR":490}
    with (work/"regions.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    by_chrom = collections.defaultdict(list)
    for r in rows:
        if all(r[b+"_n"] not in ("","0","NA") for b in BANKS):
            by_chrom[int(r["chromosome"])].append(dict(pos=r["base_pair_location"],other=r["other_allele"],
                    effect=r["effect_allele"],p=r["p_value"]))
    tabix = runpy.run_path(str(Path(ops["__file__"]).parents[1]/"hyprcoloc_study_fetch.py"))
    good, excluded, sources = [], [], []
    for chrom,group in sorted(by_chrom.items()):
        genotypes, missing, source = ops["subset"](chrom,group,names,tabix)
        good.extend(genotypes)
        excluded.extend(missing)
        sources.append(source)
        print(f"chr{chrom} matched {len(genotypes)} of {len(group)}",flush=True)
    sites = {}
    with (work/"panel.bim").open("x",newline="\n") as bim, (work/"panel.bed").open("xb") as bed:
        bed.write(b"\x6c\x1b\x01")
        for chrom,pos,ref,alt,p,packed in good:
            key = (chrom,pos,frozenset((ref,alt)))
            assert key not in sites
            marker = f"{chrom}:{pos}:{ref}:{alt}"
            sites[key] = marker
            bim.write(f"{chrom} {marker} 0 {pos} {alt} {ref}\n")
            bed.write(packed)
    with (work/"panel.fam").open("x",newline="\n") as fam:
        for i in range(len(names)):
            fam.write(f"F S{i} 0 0 0 -9\n")
    ops["tsv"](work/"groups.tsv",["fid","iid","group"],[["F",f"S{i}",pop[k]] for i,k in enumerate(names)])
    ops["tsv"](work/"unmatched.tsv",["chr","pos","other","effect","p","reason"],excluded)
    marker_rows = []
    for r in rows:
        chrom,pos = int(r["chromosome"]), int(r["base_pair_location"])
        ea,oa = r["effect_allele"],r["other_allele"]
        marker = sites.get((chrom,pos,frozenset((oa,ea))),".")
        marker_rows.append([f"{chrom}:{pos}:{oa}:{ea}",chrom,pos,ea,oa,marker,r["beta"],r["standard_error"],
                            *[r[b+"_n"] or "NA" for b in BANKS]])
    ops["tsv"](work/"summary.tsv",["variant_id","chr","pos","effect","other","panel_id","beta",
                                    "standard_error",*[b+"_n" for b in BANKS]],marker_rows)
    return dict(population=ops["POP"],population_sha256=ops["sha"](raw),
                matched=len(good),unmatched=len(excluded),sources=sources)



def finish(work, ops, scan_result, panel):
    assert scan_result["selected"] == 18759 and panel["matched"] == 4668 and panel["unmatched"] == 0
    with (work/"groups.tsv").open() as f:
        rows = list(csv.reader(f,delimiter="\t"))
    ops["tsv"](work/"selected.tsv",rows[0],[r for r in rows[1:] if r[2] in ("EUR","EAS")])
    # P200 Figure 1B cases and GCST90809428 metadata sample counts.
    ops["tsv"](work/"weights.tsv",["group","cases","controls"],
               [["EUR",7303,1571536-7303],["EAS",1301,188415-1301]])
    names = ["regions.tsv","groups.tsv","unmatched.tsv","summary.tsv","panel.bed",
             "panel.bim","panel.fam","selected.tsv","weights.tsv"]
    manifest = dict(scan=scan_result,panel=panel,files={k:ops["sha"]((work/k).read_bytes()) for k in names},
                    weights="Sensitivity only. Exclude unassigned strata. Do not infer the authors' exact mixture.",
                    case_counts=dict(url=ops["PAPER"].rsplit("/",1)[0]+"/gr1.webp",
                        sha256="7e65cdcad146f991c4f39448c09c078a5ff4d1676135d29b0cb2261c1359bda7"),
                    sample_totals=dict(url=ops["GWAS"]+"-meta.yaml",
                        sha256="f00de25f8dfb54db7dd032e49fe338d74ad325d462d21347e035555d070bfde3"))
    (work/"sources.json").write_bytes((json.dumps(manifest,indent=2)+"\n").encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--archive",type=Path,help="Optional original GCST90809428.tsv.gz")
    args = parser.parse_args()
    if not __debug__:
        print("FAIL2. Run without -O so reference checks are enabled.",file=sys.stderr)
        return 2
    ops = runpy.run_path(str(Path(__file__).resolve().parents[1]/"gwas_groups/reference.py"))
    if args.out.exists():
        print("FAIL2. Choose a new --out directory.",file=sys.stderr)
        return 2
    try:
        args.out.mkdir(parents=True)
        result = scan(args.out,ops,args.archive)
        finish(args.out,ops,result,reference(args.out,ops))
    except (FileNotFoundError,ConnectionError,TimeoutError,urllib.error.URLError) as e:
        print(f"SKIP3. Supply the original GWAS file or restore the public reference archive. {e}",file=sys.stderr)
        return 3
    except Exception as e:
        print(f"FAIL2. Discard incomplete output and check source versions and paths. {e!r}",file=sys.stderr)
        return 2
    print("WARNING. The weights describe a two-group sensitivity analysis only.",file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
