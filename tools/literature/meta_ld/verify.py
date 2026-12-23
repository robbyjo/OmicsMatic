#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently compare P200 LD with NumPy, downstream susieR and Tables S4-S9."""
import argparse
import collections
import io
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
import urllib.error
import xml.etree.ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent
ops = runpy.run_path(str(HERE.parent / "plink_strata/verify.py"))
read, digest = [ops[k] for k in ("read","digest")]
ref = runpy.run_path(str(HERE / "reference.py"))
src = runpy.run_path(str(HERE.parent / "gwas_groups/reference.py"))
fetch, sha, PAPER, WORKBOOK = [src[k] for k in ("fetch","sha","PAPER","WORKBOOK")]
N = 35713
BIN = "ld.unphased.vcor1.bin"
CS = {133184618:[5,6],133394072:[5,6],133289345:[5,6],71007227:[7],71583477:[8],93191324:[9]}


def execute(command, target, expected=0):
    result = subprocess.run(command,cwd=target,capture_output=True,timeout=900)
    if result.returncode != expected:
        raise RuntimeError((result.returncode,result.stdout[-500:],result.stderr[-750:]))
    return result.stdout.decode(errors="replace")


def calculate(java, jar, data, dest):
    cmd = [java,"-jar",jar,"susie-tools"]
    args = ["meta-ld","--input",data/"summary.tsv","--study-n","ukb_n,aou_n,mvp_n,bbj_n,finn_n",
            "--bfile",data/"panel","--groups",data/"selected.tsv","--weights",data/"weights.tsv",
            "--genome-build","GRCh38","--radius-bp","500000","--unusable","exclude","--ld-format","plink2"]
    for chrom,pos in ref["REGIONS"]:
        center = "133184618,133394072" if pos == 133289345 else str(pos)
        directory = dest/str(pos)
        execute([*cmd,*args,"--chr",str(chrom),"--center-bp",center,"--out",directory],dest)
    for option,expected in [("--weights",3),("--genome-build",2)]:
        bad = args.copy()
        bad[bad.index(option)+1] = "invalid"
        target = dest/f"error{expected}"
        execute([*cmd,*bad,"--chr","6","--center-bp","133184618","--out",target],
                dest,expected)
        assert not (target/BIN).exists()
    for chrom,pos in ref["REGIONS"]:
        directory = dest/str(pos)
        execute([*cmd,"rss-diagnostic","--variants",directory/"variants.tsv","--ld",directory/BIN,
                 "--ld-format","plink2","--sample-size",str(N),"--out",dest/f"diag{pos}"],dest)


def verify_inputs(data):
    manifest = json.loads((HERE.parents[2]/"docs/literature/meta-ld/REFERENCES.json").read_bytes())
    assert digest(data/"sources.json") == manifest["sources_sha256"]
    assert all(digest(data/k)==v for k,v in manifest["source_files"].items())
    assert len(read(data/"regions.tsv")) == 18759
    return manifest


def panel(data):
    # Decode every hard call directly and use the original FAM order.
    fam = [line.split()[:2] for line in (data/"panel.fam").read_text().splitlines()]
    pop = {(r["fid"],r["iid"]):r["group"] for r in read(data/"groups.tsv")}
    labels = np.array([pop[tuple(person)] for person in fam])
    assert collections.Counter(labels)=={"EUR":633,"EAS":585,"AMR":490}
    n = len(fam)
    bed = (data/"panel.bed").read_bytes()
    assert bed[:3]==b"\x6c\x1b\x01"
    packed = np.frombuffer(bed,dtype=np.uint8,offset=3).reshape(-1,(n+3)//4)
    idx = np.arange(n)
    calls = np.array([2.0,np.nan,1.0,0.0])[(packed[:,idx//4] >> (2*(idx%4))) & 3]
    sites = {}
    for i,line in enumerate((data/"panel.bim").read_text().splitlines()):
        chrom,name,_,pos,a,b = line.split()
        sites[(chrom,pos,frozenset((a,b)))] = (name,a,calls[i])
    assert len(sites)==len(calls)==4668
    return sites,labels


def compare_matrix(data,dest,sites,labels,chrom,pos):
    directory = dest/str(pos)
    ids,z,alleles = [],[],[]
    retained,skipped,excluded = {},set(),set()
    groups = ["EUR","EAS"]
    index = [labels==g for g in groups]
    for row in read(data/"regions.tsv"):
        c,bp,a,b = [row[k] for k in ("chromosome","base_pair_location","effect_allele","other_allele")]
        if c != str(chrom) or abs(int(bp)-pos)>500000:
            continue
        key = f"{c}:{bp}:{b}:{a}"
        if not all(int(row[k+"_n"] or "0") > 0 for k in ref["BANKS"]):
            skipped.add(key)
            continue
        marker,first,calls = sites[(c,bp,frozenset((a,b)))]
        effect = calls if a==first else 2-calls
        if any(not np.isfinite(effect[ix]).all() or np.ptp(effect[ix])==0 for ix in index):
            excluded.add(key)
            continue
        retained[key] = (marker,"1" if a==first else "-1")
        ids.append(key)
        z.append(float(row["beta"])/float(row["standard_error"]))
        alleles.append(effect)
    audit = read(directory/"selection.tsv")
    assert len(audit)==len(retained)+len(excluded)+len(skipped)
    assert {r["variant_id"]:(r["panel_id"],r["a1_sign"]) for r in audit if r["status"]=="KEPT"}==retained
    assert {r["variant_id"] for r in audit if r["status"]=="NOT_SHARED"}==skipped
    assert {r["variant_id"] for r in audit if r["status"]=="EXCLUDED"}==excluded
    variants = read(directory/"variants.tsv")
    assert ids == [r["variant_id"] for r in variants] == (directory/(BIN+".vars")).read_text().splitlines()
    assert z == [float(r["z"]) for r in variants]
    sizes = np.array([4/(1/7303+1/1564233),4/(1/1301+1/187114)])
    weights = sizes/sizes.sum()
    computed = read(directory/"weights.tsv")
    assert [r["group"] for r in computed]==groups and [int(r["samples"]) for r in computed]==[633,585]
    np.testing.assert_allclose([float(r["weight"]) for r in computed],weights,rtol=1e-14)
    calls = np.asarray(alleles)
    expected = sum(w*np.corrcoef(calls[:,ix]) for ix,w in zip(index,weights))
    ld = np.fromfile(directory/BIN,dtype="<f8").reshape(expected.shape)
    assert np.array_equal(ld,ld.T) and (ld.diagonal()==1).all()
    error = float(np.max(np.abs(ld-expected)))
    assert error < 1e-11
    stats = dict(chromosome=chrom,center_bp=pos,in_window=len(audit),not_shared=len(skipped),
                 excluded=len(excluded),kept=len(ids),a1_reversed=sum(k[1]=="-1" for k in retained.values()),
                 cells=ld.size,max_abs_error=error,matrix_sha256=digest(directory/BIN),
                 z_sha256=digest(directory/"variants.tsv"),selection_sha256=digest(directory/"selection.tsv"))
    return stats,ld,ids,dict(zip(ids,z))


def tables(local):
    def payload(url, checksum):
        raw = (local / url.rsplit("/",1)[1]).read_bytes() if local else fetch(url)
        if sha(raw) != checksum:
            raise ValueError("Public paper file differs from verified edition")
        return raw

    paper = payload(PAPER, "a4302e5a85f213028cbe3cd664b4f97a3ceb06651c43def1e1815c4d3ea764d9")
    raw = payload(WORKBOOK, "f2b5c2c595e0797a900c7d15a7b7f4b4f3206a3d74eff6437bde30db21225da1")
    t2 = ET.fromstring(paper).findall(".//table-wrap")[1].findall(".//tbody/tr")
    index = [["".join(c.itertext()).strip() for c in row] for row in t2]
    assert len(index) == 5
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        sheets = [s.attrib["name"] for s in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def sheet(i):
            assert sheets[i] == f"Table S{i}"
            result = []
            root = ET.fromstring(book.read(f"xl/worksheets/sheet{i+1}.xml"))
            for row in root.findall(".//{*}row"):
                record = {}
                for cell in row.findall("{*}c"):
                    val = cell.findtext("{*}v")
                    if val is not None:
                        key = re.sub("[0-9]","",cell.get("r"))
                        record[key] = strings[int(val)] if cell.get("t") == "s" else val
                if record:
                    result.append(record)
            return result[2:]

        tables = {i:sheet(i) for i in range(4,10)}
    assert [len(tables[i]) for i in range(4,10)] == [5,15,6,81,29,2]
    return tables


def check_fit(dest,pos,stats,ld,ids,z,tables):
    directory = dest/str(pos)
    fit, = read(directory/"reference.tsv")
    diag, = read(dest/f"diag{pos}"/"diagnostic.tsv")
    assert diag["method"]=="null-mle" and int(diag["variants"]) == len(ids) and int(diag["sample_size"])==N
    assert abs(float(diag["s"])-float(fit["s"])) < 1e-8
    assert fit["converged"]=="TRUE"
    posterior = read(directory/"posterior.tsv")
    assert ids == [r["variant_id"] for r in posterior]
    pip = {r["variant_id"]:float(r["pip"]) for r in posterior}
    members = collections.defaultdict(list)
    for r in read(directory/"sets.tsv"):
        members[r["set"]].append(r)
    sets = {}
    for key,rows in members.items():
        markers = [r["variant_id"] for r in rows]
        lead = max(markers,key=pip.get)
        sets[key] = dict(size=len(markers),coverage=float(rows[0]["coverage"]),
                         top=lead,top_pip=pip[lead])
    stats.update(rank=int(diag["rank"]),s=float(diag["s"]),susieR_s=float(fit["s"]),
                 reference=fit["reference"],converged=True,iterations=int(fit["iterations"]),
                 warnings=(directory/"warnings.txt").read_text().splitlines(),sets=sets)
    comparisons = {}
    for i in CS.get(pos,[]):
        published = tables[i]
        cs = {row["A"] for row in published}
        have = sorted(cs.intersection(ids))
        missing = sorted(cs.difference(ids))
        indices = [ids.index(key) for key in have]
        local = ld[np.ix_(indices,indices)]
        same,opposite,other = [],[],[]
        for row in published:
            key = row["A"]
            if key in z:
                reported = float(row["B"])
                target = same if abs(z[key]-reported)<1e-10 else opposite if abs(z[key]+reported)<1e-10 else other
                target.append(key)
        leader = max(published,key=lambda r:float(r["C"]))
        overview = tables[4][i-5]
        assert int(overview["B"]) == len(cs)
        comparisons[f"S{i}"] = dict(count=len(cs),missing=missing,same_z=len(same),
            reversed_z=len(opposite),other_z=len(other),reported_median_abs_r=float(overview["D"]),
            observed_median_abs_r=float(np.median(np.abs(local[np.triu_indices(len(indices),1)]))) if len(have)>1 else None,
            reported_top=leader["D"],reported_top_id=leader["A"],reported_max_pip=float(leader["C"]),
            sensitivity_pip_at_reported_top=pip.get(leader["A"]),
            shared_with_sets={s:len(cs.intersection(r["variant_id"] for r in rows)) for s,rows in members.items()})
        detail = [(r["A"],r["D"],r["B"],z.get(r["A"]),r["C"],pip.get(r["A"])) for r in published]
        ops["table"](directory/f"S{i}.tsv",[("id","rsid","reported_z","deposited_z","reported_pip","sensitivity_pip"),*detail])
    return comparisons


def compare(data,dest,local):
    manifest = verify_inputs(data)
    tables_in = tables(local)
    sites,labels = panel(data)
    stats,comparisons = [],{}
    for chrom,pos in ref["REGIONS"]:
        report,ld,ids,z = compare_matrix(data,dest,sites,labels,chrom,pos)
        cases = check_fit(dest,pos,report,ld,ids,z,tables_in)
        if pos in (133184618,133394072):
            report["index_window_comparison"] = cases
        else:
            comparisons.update(cases)
        stats.append(report)
    return dict(reference_sha256=manifest["sha256"],numpy=np.__version__,summary_rows=18759,
                shared_union=4668,reference_people=1708,weights=read(dest/"133184618"/"weights.tsv"),
                rss_n=N,windows=stats,reported=comparisons,exit_checks=[3,2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,required=True)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--library",type=Path)
    parser.add_argument("--paper-dir",type=Path,help="Offline directory with PMC13393102.2.xml and mmc2.xlsx")
    a = parser.parse_args()
    if not __debug__ or a.work.exists():
        print("FAIL2. Use a new --work directory and run without -O.",file=sys.stderr)
        return 2
    try:
        global np
        import numpy as np
        if not a.jar.is_file():
            raise FileNotFoundError(a.jar)
        data,dest = a.data.resolve(),a.work.resolve()
        verify_inputs(data)
        dest.mkdir(parents=True)
        calculate(a.java,a.jar.resolve(),data,dest)
        for _,pos in ref["REGIONS"]:
            cmd = [a.rscript,"--vanilla",HERE/"reference.R",dest/str(pos),str(N),
                   a.library.resolve() if a.library else ""]
            result = subprocess.run(cmd,cwd=dest,timeout=900)
            if result.returncode==3:
                return 3
            result.check_returncode()
        report = compare(data,dest,a.paper_dir)
    except (ImportError,FileNotFoundError,ConnectionError,TimeoutError,urllib.error.URLError) as e:
        print(f"SKIP3. Check Java, R, susieR, NumPy and the public files. {e}",file=sys.stderr)
        return 3
    except Exception as e:
        print(f"FAIL2. Check input hashes, diagnostic and convergence. {e!r}",file=sys.stderr)
        return 2
    print("WARNING. Review the original Z signs and credible sets against this sensitivity analysis.",file=sys.stderr)
    print(json.dumps(report,indent=2,allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
