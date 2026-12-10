"""Create the deterministic P078 public position-filter ZIP and verify both GCS references."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZIP_STORED, ZipFile, ZipInfo

ARCHIVE_SHA = "877f6e5c30f528e870b9c164a0782a3db9ad9430b8af8ceb1aa1015a89e44a9b"
MAP_SHA = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
MAP_GENERATION = "gs://fhs-data/joehanes/omicsmatic/references/ancibd/original-pair-v1/data/map/v51.1_1240k.snp#1796445092180745"
URI = "gs://fhs-data/joehanes/omicsmatic/references/ped-sim/P078-marker-filters-v1/position-filters-ch1-22.zip"
VIGNETTE = "https://www.dropbox.com/sh/q18yyrffbdj1yv1/AAC1apifYB_oKB8SNrmQQ-26a?dl=1"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def file_sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def full_readback(uri, raw, restore_name):
    meta = json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    version = uri.partition("#")[0] + "#" + str(meta["generation"])
    if "#" in uri and version != uri:
        raise ValueError("Unexpected object generation")
    actual = subprocess.check_output(["gcloud","storage","cat",version])
    if raw != actual or int(meta["size"]) != len(raw):
        raise ValueError(version + " byte mismatch")
    return {"uri":version.split("#")[0], "generation":str(meta["generation"]), "generation_uri":version,
            "bytes":len(actual), "sha256":sha(actual), "gcs_crc32c":meta["crc32c_hash"],
            "complete_exact_generation_readback":True,"restore":["gcloud","storage","cp",version,restore_name]}


def check_map(path, archive):
    raw = path.read_bytes()
    if len(raw)!=77679819 or sha(raw)!=MAP_SHA:
        raise ValueError("The independent Dataverse AADR marker map does not match the expected bytes")
    with ZipFile(archive) as z:
        if z.read("data/map/v51.1_1240k.snp")!=raw:
            raise ValueError("Map bytes in the author vignette differ")
    result=full_readback(MAP_GENERATION, raw, path.name)
    result.update({"source":"https://dataverse.harvard.edu/api/access/datafile/7052539",
                   "dataverse_file_id":7052539,"source_release":"v54.1 1240K public",
                   "author_vignette_member":"data/map/v51.1_1240k.snp",
                   "dataverse_v54_1_payload_matches_earlier_vignette_v51_1_named_map":True,
                   "earlier_receipt":"../ancibd/ORIGINAL-PAIR-REFERENCES.json"})
    return result


def check_bundle(archive, filters, work):
    if archive.stat().st_size!=1332712796 or file_sha(archive)!=ARCHIVE_SHA:
        raise ValueError("Unrecognized public vignette ZIP")
    bundle = work / URI.rsplit("/",1)[1]
    members={}
    with ZipFile(archive) as original, ZipFile(bundle,"x",compression=ZIP_STORED) as out:
        for chrom in range(1,23):
            name=f"snps_bcftools_ch{chrom}.csv"
            member="data/filters/"+name
            raw=original.read(member)
            if raw!=(filters/name).read_bytes():
                raise ValueError(member+" differs from its extracted counterpart")
            positions=[]
            for line in raw.splitlines():
                chromosome, bp = line.split(b"\t")
                if chromosome!=str(chrom).encode() or not bp.isdigit() or int(bp)<=0:
                    raise ValueError(member+" is not a chromosome/position table")
                positions.append(int(bp))
            entry=ZipInfo(member,date_time=(1980,1,1,0,0,0))
            entry.create_system=3
            entry.external_attr=0o100644 << 16
            entry.compress_type=ZIP_STORED
            out.writestr(entry,raw)
            members[member]={"chromosome":chrom,"bytes":len(raw),"sha256":sha(raw),"rows":len(positions),
                             "distinct_positions":len(set(positions)),"minimum_bp":min(positions),"maximum_bp":max(positions)}
    with ZipFile(bundle) as restored:
        if restored.namelist()!=list(members) or restored.testzip() is not None:
            raise ValueError("Bundle verification failed")
        if any(sha(restored.read(n))!=m["sha256"] for n,m in members.items()):
            raise ValueError("Bundled member digest mismatch")
    creation=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(bundle),URI],capture_output=True,text=True)
    if creation.returncode and "412" not in creation.stderr:
        raise RuntimeError(creation.stderr)
    record=full_readback(URI,bundle.read_bytes(),bundle.name)
    record.update({"source":VIGNETTE,"source_zip_bytes":archive.stat().st_size,"source_zip_sha256":ARCHIVE_SHA,
                   "encoding":"ZIP_STORED in autosomal chromosome order; DOS epoch; Unix regular file mode 0644; original member bytes",
                   "content":"Tab-separated chromosome and physical position in base pairs. No genotypes.",
                   "total_marker_rows":sum(s["rows"] for s in members.values()), "members":members,
                   "restore_members":["python3","-m","zipfile","-e",bundle.name,"restored-filters"]})
    return record


def main(archive, filters, marker_map, work):
    work.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        map_job=pool.submit(check_map,marker_map,archive)
        bundle_job=pool.submit(check_bundle,archive,filters,work)
        bundle=bundle_job.result()
        remap=map_job.result()
    with (work/"MARKER-REFERENCES.json").open("x") as out:
        json.dump({"status":"PASS","study":"P078","filter_bundle":bundle,"aadr_marker_map":remap,
                   "role":"Public reference data for a marker-density reconstruction. The original paper-specific HDF5 arrays were not released."},out,indent=2)
        out.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("vignette_zip","unpacked_filters","dataverse_marker_map","work_dir"):
        p.add_argument(arg,type=Path)
    a=p.parse_args()
    main(a.vignette_zip,a.unpacked_filters,a.dataverse_marker_map,a.work_dir)
