"""Archive the exact public P078 aggregate AF tables, reusing the existing chromosome 3 object."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from zipfile import ZIP_STORED, ZipFile, ZipInfo
from study_marker_references import ARCHIVE_SHA, VIGNETTE, file_sha, full_readback, sha

EXISTING = "gs://fhs-data/joehanes/omicsmatic/references/ancibd/original-pair-v1/data/afs/v51.1_1240k_AF_ch3.tsv#1796445100448634"
CHR3_SHA = "9006eec00409d99cc0b9dc17a2a408adc7f7954cf5ca71d401d09fbf0e806700"
URI = "gs://fhs-data/joehanes/omicsmatic/references/ped-sim/P078-marker-filters-v1/vignette-aggregate-af-ch1-2-4-22.zip"


def member(chrom):
    return f"data/afs/v51.1_1240k_AF_ch{chrom}.tsv"


def inspect(raw, chrom):
    rows = iter(raw.splitlines())
    if next(rows) != b"pos\taf\tch":
        raise ValueError("Unexpected AF schema")
    positions = []
    missing = 0
    for line in rows:
        pos, af, ch = line.split(b"\t")
        if int(ch)!=chrom or not pos.isdigit() or int(pos)<=0:
            raise ValueError("Invalid chromosome/position")
        positions.append(int(pos))
        if af.lower() in (b"",b"na",b"nan"):
            missing += 1
        elif not 0 <= float(af) <= 1:
            raise ValueError("Invalid allele frequency")
    return {"chromosome":chrom,"bytes":len(raw),"sha256":sha(raw),"rows":len(positions),
            "distinct_positions":len(set(positions)),"minimum_bp":min(positions),"maximum_bp":max(positions),
            "missing_frequency_values":missing,"original_row_order_preserved":True}


def original_chromosome_three(archive):
    with ZipFile(archive) as original:
        raw = original.read(member(3))
    if sha(raw)!=CHR3_SHA:
        raise ValueError("Unexpected original chromosome 3")
    return full_readback(EXISTING,raw,member(3))


def main(archive, work):
    if archive.stat().st_size!=1332712796 or file_sha(archive)!=ARCHIVE_SHA:
        raise ValueError("Unexpected public vignette")
    work.mkdir(exist_ok=True,parents=True)
    bundle=work/URI.rsplit("/",1)[1]
    members={}
    with ThreadPoolExecutor(max_workers=1) as pool:
        previous=pool.submit(original_chromosome_three,archive)
        with ZipFile(archive) as original, ZipFile(bundle,"x") as out:
            for chrom in range(1,23):
                name=member(chrom)
                raw=original.read(name)
                members[name]=inspect(raw,chrom)
                members[name]["restore_from"]="existing_chromosome_3" if chrom==3 else "bundle"
                if chrom!=3:
                    info=ZipInfo(name,date_time=(1980,1,1,0,0,0))
                    info.create_system=3
                    info.external_attr=0o100644 << 16
                    info.compress_type=ZIP_STORED
                    out.writestr(info,raw)
        with ZipFile(bundle) as restored:
            if restored.namelist()!=[n for n in members if n!=member(3)] or restored.testzip() is not None:
                raise ValueError("Member list/integrity mismatch")
            if any(sha(restored.read(n))!=members[n]["sha256"] for n in restored.namelist()):
                raise ValueError("Bundled member hash mismatch")
        cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(bundle),URI],capture_output=True,text=True)
        if cp.returncode and "412" not in cp.stderr:
            raise RuntimeError(cp.stderr)
        saved=full_readback(URI,bundle.read_bytes(),bundle.name)
        saved["restore_members"]=["python3","-m","zipfile","-e",bundle.name,"."]
        chr3=previous.result()
    report={"status":"PASS","source":VIGNETTE,"source_zip_bytes":archive.stat().st_size,"source_zip_sha256":ARCHIVE_SHA,
        "description":"Exact ordered per-marker public allele-frequency records. Original columns are pos, af and ch.",
        "encoding":"ZIP_STORED, original bytes, increasing chromosome order, DOS epoch, Unix file mode 0644.",
        "restore_in_order":["Restore the bundle and extract it in an empty directory.","In that directory, restore the separate chromosome 3 generation to data/afs/."],
        "total_members":len(members),"total_member_bytes":sum(v["bytes"] for v in members.values()),
        "total_marker_rows":sum(v["rows"] for v in members.values()),
        "bundle":saved,"existing_chromosome_3":chr3,"members":members}
    with (work/"MARKER-AF-REFERENCES.json").open("x") as out:
        json.dump(report,out,indent=2)
        out.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vignette_zip",type=Path)
    parser.add_argument("working_directory",type=Path)
    a=parser.parse_args()
    main(a.vignette_zip,a.working_directory)
