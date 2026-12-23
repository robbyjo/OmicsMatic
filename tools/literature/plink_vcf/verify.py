#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare whole-array UK Biobank marker recodes with original PLINK. All calls are synthetic."""
import argparse
import collections
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

QC_SHA = "a7212144262ed712a5cd2bf2abb9f8e939c6646eeb4c86e4d17e24a531a336d8"
SEX = [1,2,0,2,1,2,1,2,1,0,2]
NAMES = [f"S{i}" for i in range(len(SEX))]
FAM = "".join(f"F{s} {s} 0 0 {sex} -9\n" for s,sex in zip(NAMES,SEX))


def source(path):
    data = path.read_bytes()
    if path.name.endswith(".gz"):
        data = gzip.decompress(data)
    assert hashlib.sha256(data).hexdigest() == QC_SHA
    return data


def calls(index, chrom):
    # Vary founder major alleles, strand-neutral pairs, missing calls and the final partial byte.
    genotypes = []
    for j,sex in enumerate(SEX):
        code = ((index * 37 + j * 13) >> (j % 4)) & 3
        if chrom in (23,24) and sex==1 and code==2:
            code = 3
        if chrom==24 and sex!=1:
            code = 1
        genotypes.append(code)
    return sum(code << (2*i) for i,code in enumerate(genotypes)).to_bytes(3,"little")


def generate(path, root):
    data = source(path)
    root.mkdir()
    (root/"people.fam").write_text(FAM, encoding="ascii")
    groups = collections.defaultdict(list)
    for i,line in enumerate(data.splitlines()[1:]):
        name,_,_,c,p,a,b,_,h = line.decode("ascii").split()
        groups[int(c)].append((name,p,a,b,h,i))
    counts = {}
    with (root/"all.bed").open("wb") as combined, (root/"all.bim").open("w",encoding="ascii") as index:
        combined.write(b"\x6c\x1b\x01")
        for c,group in sorted(groups.items()):
            folder = root/str(c)
            folder.mkdir()
            with (folder/"x.bed").open("wb") as bed, (folder/"x.bim").open("w",encoding="ascii") as bim, \
                    (folder/"qc.vcf").open("w",encoding="ascii") as qc, (folder/"phase.txt").open("w",encoding="ascii") as phase:
                bed.write(b"\x6c\x1b\x01")
                qc.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                selected = 0
                for name,p,a,b,h,i in group:
                    left,right = (a,b) if i%2 else (b,a)
                    row = f"{c}\t{name}\t0\t{p}\t{left}\t{right}\n"
                    bim.write(row)
                    index.write(row)
                    bts = calls(i,c)
                    bed.write(bts)
                    combined.write(bts)
                    label = {23:"X",24:"Y",25:"XY",26:"MT"}.get(c,c)
                    qc.write(f"{label}\t{p}\t{name}\t{a}\t{b}\t.\t.\t.\n")
                    if h=="1":
                        selected+=1
                        phase.write(name+"\n")
                counts[str(c)] = [len(group),selected]
    assert sum(v[0] for v in counts.values())==805426
    assert sum(v[1] for k,v in counts.items() if int(k)<23)==670741
    assert counts["23"][1]==16601 and counts["25"]==[1357,1239]
    return counts


def execute(command, folder, expected=0):
    r = subprocess.run(command,cwd=folder,capture_output=True,timeout=600)
    if r.returncode!=expected:
        raise ValueError((r.returncode,r.stdout[-450:],r.stderr[-650:]))
    return r.stdout.decode(errors="replace")


def signature(path, select=None):
    checksum = hashlib.sha256()
    count = 0
    with path.open("rb") as stream:
        for line in stream:
            if line.startswith(b"##"):
                continue
            if not line.startswith(b"#CHROM"):
                if select is not None and line.split(b"\t",3)[2] not in select:
                    continue
                count+=1
            checksum.update(line.rstrip(b"\n\r")+b"\n")
    return dict(variants=count,fields=count*len(SEX),sha256=checksum.hexdigest())


def original(plink, root, mode):
    refs = {}
    for c in range(1,27):
        if c==25 or (c>23 and mode=="r036"):
            continue
        d = root/str(c)
        options = ["--bed","x.bed","--bim","x.bim","--fam","../people.fam","--memory","192","--threads","1"]
        if mode=="r047":
            options += ["--output-chr","chrM","--keep-allele-order","--a2-allele","qc.vcf","4","3","#","--recode","vcf-iid"]
            label = "chr"+str({23:"X",24:"Y",26:"M"}.get(c,c))
            wanted = None
        else:
            options += ["--recode","vcf"]
            label = str(c)
            wanted = set((d/"phase.txt").read_bytes().splitlines())
        execute([plink,*options,"--out",mode],d)
        refs[label] = signature(d/(mode+".vcf"),wanted)
    return refs


def compare(cmd, data, dest, root, mode, truth):
    folder = dest/mode
    execute([*cmd, "--bed",root/"all.bed","--bim",root/"all.bim","--fam",root/"people.fam",
             "--mode",mode,"--genome-build","GRCh37","--ukb-qc",data,"--out",folder],dest)
    assert set(p.stem for p in folder.glob("*.vcf"))==set(truth)
    for label, target in truth.items():
        path = folder/(label+".vcf")
        actual = signature(path)
        if actual!=target:
            raise ValueError((mode,label,actual,target))
    status, origin = collections.Counter(), collections.Counter()
    with (folder/"markers.tsv").open() as stream:
        assert stream.readline().split()==["bim_row","id","chromosome","bp","status","file","ref","alt","ref_from"]
        for i,row in enumerate(stream,1):
            fields = row.split()
            assert int(fields[0])==i
            status[fields[4]]+=1
            origin[fields[-1]]+=1
    assert sum(status.values())==805426 and status["OMIT_XY"]==1357
    assert status["KEPT"]==sum(v["variants"] for v in truth.values())
    assert origin["A1"]+origin["A2"]==status["KEPT"]
    return dict(status=dict(status),ref_from=dict(origin),chromosomes=truth)


def edge_cases(cmd, plink, dest):
    summary = {}
    for case in ("clean","male-het","nonmale-y","no-parents","no-founders"):
        folder = dest/case
        folder.mkdir()
        records = []
        fam = FAM
        if case!="no-parents":
            start = 0 if case=="no-founders" else 7
            for name in NAMES[start:]:
                fam = fam.replace(f" {name} 0 0 ",f" {name} dad mom ")
        (folder/"g.fam").write_text(fam,encoding="ascii")
        with (folder/"g.bed").open("wb") as f:
            f.write(b"\x6c\x1b\x01")
            for chrom in (1,2,23,24,25,26):
                for i in range(100):
                    records.append(f"{chrom} v{chrom}_{i} 0 {i+1} AC A\n")
                    packed = bytearray(calls(10*chrom+i,chrom))
                    if chrom==23 and case=="male-het" and i==2:
                        packed[0] = (packed[0] & ~3) | 2
                    if chrom==24 and case=="nonmale-y" and i==2:
                        packed[0] &= ~12
                    f.write(packed)
        (folder/"g.bim").write_text("".join(records),encoding="ascii")
        matched = {}
        for mode in ("major","keep"):
            run = [plink,"--bfile","g","--recode","vcf-fid","--memory","128","--out",mode]
            if mode=="keep":
                run.append("--keep-allele-order")
            execute(run,folder)
            execute([*cmd,"--mode",mode,"--bfile","g","--sample-id","fid","--genome-build","GRCh38","--out",mode],folder)
            truth = signature(folder/(mode+".vcf"))
            observed = signature(folder/mode/"genotypes.vcf")
            if truth!=observed:
                raise ValueError((case,mode,truth,observed))
            matched[mode]=observed
        summary[case]=matched
    return summary


def contigs(path):
    with path.open("rb") as stream:
        found = []
        for line in stream:
            if not line.startswith(b"##"):
                break
            if line.startswith(b"##contig="):
                found.append(line.strip())
    return found


def filtered_x(cmd, plink, dest):
    folder = dest/"filtered-x"
    folder.mkdir()
    (folder/"g.fam").write_text("a male 0 0 1 -9\na female 0 0 2 -9\n",encoding="ascii")
    (folder/"g.bim").write_text("23 p 0 34 A C\n23 q 0 56 T G\n23 r 0 78 A G\n",encoding="ascii")
    (folder/"g.bed").write_bytes(bytes([108,27,1,14,12,0]))
    (folder/"qc.txt").write_text(
        "rs_id chromosome position allele1_ref allele2_alt strand in_Phasing_Input\n"
        "p 23 34 A C + 0\nq 23 56 G T + 1\nr 23 78 A G + 0\n",encoding="ascii")
    execute([plink,"--bfile","g","--recode","vcf","--memory","128","--out","full"],folder)
    execute([*cmd,"--bfile","g","--genome-build","GRCh37","--mode","r036",
             "--ukb-qc","qc.txt","--out","selected"],folder)
    plink_file,observed = folder/"full.vcf",folder/"selected/23.vcf"
    assert signature(plink_file,{b"q"})==signature(observed)
    assert contigs(plink_file)==contigs(observed)==[b"##contig=<ID=23,length=79>"]
    return signature(observed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",required=True,type=Path)
    parser.add_argument("--markers",required=True,type=Path)
    parser.add_argument("--work",required=True,type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--plink",required=True,type=Path,help="PLINK 1.9")
    parser.add_argument("--plink-2017",type=Path,help="Also compare with a local 1.90b5 build")
    args = parser.parse_args()
    dest = args.work.resolve()
    if not __debug__ or dest.exists():
        print("FAIL2. Run without -O and supply a fresh directory.",file=sys.stderr)
        return 2
    try:
        data = args.markers.resolve()
        binary = args.plink.resolve()
        for path in [data,binary,args.jar,args.plink_2017]:
            if path is not None and not path.is_file():
                raise FileNotFoundError(path)
        dest.mkdir(parents=True)
        version = execute([binary,"--version"],dest).strip()
        if not version.startswith("PLINK v1.9"):
            raise ValueError("Use PLINK 1.9")
        panel = dest/"panel"
        counts = generate(data,panel)
        cmd = [args.java,"-Xmx2g","-jar",args.jar.resolve(),"plink-tools","--task","vcf"]
        results = dict(version=version,simulated_people=len(SEX),reference_counts=counts)
        for mode in ("r047","r036"):
            matches = original(binary,panel,mode)
            results[mode]=compare(cmd,data,dest,panel,mode,matches)
            for label in matches:
                c = label[3:] if label.startswith("chr") else label
                c = {"X":"23","Y":"24","M":"26"}.get(c,c)
                assert contigs(panel/c/(mode+".vcf"))==contigs(dest/mode/(label+".vcf"))
        results["filtered_x"]=filtered_x(cmd,binary,dest)
        results["edge_cases"]=edge_cases(cmd,binary,dest)
        errors = []
        for name,option,code in [("absent",["--ukb-qc","missing.txt","--genome-build","GRCh37"],3),
                                 ("assembly",["--ukb-qc",data,"--genome-build","GRCh38"],2)]:
            execute([*cmd,"--mode","r047","--bed",panel/"1/x.bed","--bim",panel/"1/x.bim","--fam",panel/"people.fam",*option,"--out",name],dest,code)
            assert not list((dest/name).glob("*.vcf"))
            errors.append(code)
        results["exit_checks"]=errors
        if args.plink_2017:
            legacy = args.plink_2017.resolve()
            banner = execute([legacy,"--version"],dest).strip()
            if not banner.startswith("PLINK v1.90b5"):
                raise ValueError("Check the 2017 PLINK version")
            assert original(legacy,panel,"r036")==results["r036"]["chromosomes"]
            results["historical"]=banner
        print(json.dumps(results,indent=2,sort_keys=True))
        print("WARNING. Marker annotations are public. Calls and IDs are simulated.",file=sys.stderr)
        return 0
    except FileNotFoundError as e:
        print(f"SKIP3. Check the PLINK, JAR, Java and marker paths. {e}",file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2. Check the reference digest and original PLINK outputs before use. {exc!r}",file=sys.stderr)
        return 2


if __name__=="__main__":
    sys.exit(main())
