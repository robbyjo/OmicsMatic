"""Restore the ten source-reviewed Danish soil Nitrosotalea assemblies and independent quality records."""
import argparse
import csv
import gzip
from hashlib import md5, sha256
import json
from pathlib import Path
from time import sleep
from urllib.request import Request, urlopen


PROJECT = "PRJNA1071982"
ACCESSIONS = tuple("GCA_" + number + ".1" for number in
                   ("049279315", "049280955", "049282775", "049588755", "049675625",
                    "049677745", "049697075", "049697295", "049792975", "049795075"))
BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/"


def get(url):
    for attempt in range(4):
        try:
            with urlopen(Request(url, headers={"User-Agent": "OmicsMatic published study data check"}), timeout=90) as f:
                return f.read()
        except OSError:
            if attempt == 3:
                raise
            sleep(2**attempt)


def read_published(root):
    with (root/"P054-samples.csv").open(encoding="utf-8-sig") as source:
        assert next(source).startswith("Supplementary Data 6:")
        samples = {r["fieldsample_barcode"]: r for r in csv.DictReader(source, delimiter=";")}
    with (root/"P054-phylo-meta.tsv").open() as source:
        representatives = {r["bin"].strip("'"): int(r["bins_n"]) for r in csv.DictReader(source, delimiter="\t")}
    with (root/"P054-nitrososphaeraceae-ENA.tsv").open() as source:
        soil = {r["accession"]+".1": r for r in csv.DictReader(source, delimiter="\t") if r["scientific_name"] == "Nitrosotalea sp."}
    assert set(soil)==set(ACCESSIONS) and len(representatives)==5518 and sum(representatives.values())==19253
    with gzip.open(root/"GTDB-ar53-r232.tsv.gz", "rt") as source:
        quality = {r["accession"][3:]: r for r in csv.DictReader(source, delimiter="\t") if r["accession"][3:] in soil}
    assert set(quality)==set(soil)
    return samples, representatives, soil, quality


def prepare(refs, output):
    samples, representatives, soil, quality = read_published(refs)
    output.mkdir(parents=True,exist_ok=True)
    fastas=output/"fastas"
    fastas.mkdir(exist_ok=True)
    records=[]
    for accession in ACCESSIONS:
        row=soil[accession]
        assert row["environment_biome"]=="Soil" and row["study_accession"]==PROJECT
        barcode,bin_number=row["isolate"].split("_ilm_asm_bin")
        assert bin_number.isdigit()
        sample=samples[barcode]
        assert sample["mfd_sampletype"].lower()=="soil" and sample["mfd_hab1"] in {"Forests","Bogs, mires and fens","Temperate heath and scrub"}
        name=sample["internal_name"].removesuffix(".fastq.gz")+"."+bin_number
        gtdb=quality[accession]
        assert gtdb["gtdb_taxonomy"].startswith("d__Archaea;") and ";g__Nitrosotalea;s__Nitrosotalea " in gtdb["gtdb_taxonomy"]
        assembly=row["assembly_name"]
        url="https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"+accession+"/dataset_report"
        meta=json.loads(get(url))["reports"]
        assert len(meta)==1 and meta[0]["accession"]==accession and meta[0]["organism"]["organism_name"]=="Nitrosotalea sp."
        info=meta[0]["assembly_info"]
        traits={a["name"]:a["value"] for a in info["biosample"]["attributes"]}
        assert info["bioproject_accession"]==PROJECT and info["assembly_status"]=="current" and info["assembly_name"]==assembly
        assert traits["env_broad_scale"]=="Soil" and traits["isolate"]==row["isolate"] and "soil" in traits["isolation_source"].lower()
        digits=accession.split("_")[1][:9]
        prefix=accession+"_"+assembly
        directory=BASE+"GCA/"+"/".join(digits[i:i+3] for i in (0,3,6))+"/"+prefix+"/"
        genome_name=prefix+"_genomic.fna.gz"
        sums=dict((p.removeprefix("./"),h) for h,p in (line.split() for line in get(directory+"md5checksums.txt").decode().splitlines()))
        packed=refs/genome_name
        if not packed.exists():packed.write_bytes(get(directory+genome_name))
        data=packed.read_bytes()
        assert md5(data).hexdigest()==sums[genome_name]
        raw=gzip.decompress(data)
        assert raw.startswith(b">") and b"\n" in raw
        destination=fastas/(name+".fa")
        if destination.exists():assert destination.read_bytes()==raw
        else:destination.write_bytes(raw)
        records.append(dict(accession=accession,source_url=directory+genome_name,compressed_bytes=len(data),
                            source_md5=sums[genome_name],source_sha256=sha256(data).hexdigest(),uncompressed_sha256=sha256(raw).hexdigest(),
                            paper_bin=name,published_representative_cluster_size=representatives.get(name),gtdb_r232_species=gtdb["gtdb_taxonomy"].split(";")[-1],
                            r232_checkm2_completeness=float(gtdb["checkm2_completeness"]),r232_checkm2_contamination=float(gtdb["checkm2_contamination"]),
                            soil_habitat=sample["mfd_hab1"],biosample=row["sample_accession"]))
    with (output/"genomeInfo.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["genome","completeness","contamination"])
        writer.writerows((r["paper_bin"]+".fa",r["r232_checkm2_completeness"],r["r232_checkm2_contamination"]) for r in records)
    result=dict(status="PASS",project=PROJECT,restricted_selection="All 10 assemblies in the public project identified independently as soil Nitrosotalea by ENA and GTDB. The type species is an environmental ammonia-oxidizing archaeon.",
                taxonomy_release="GTDB R232",release_quality_source="GTDB R232 CheckM2; the paper gives CheckM2 v1.0.2 but does not publish these values in its representative roster.",
                known_representatives=sum(r["published_representative_cluster_size"] is not None for r in records),records=records)
    (output/"sources.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references",required=True,type=Path)
    parser.add_argument("--work",required=True,type=Path)
    a=parser.parse_args()
    s=prepare(a.references,a.work)
    print(json.dumps({"vetted_assemblies":len(s["records"]),"published_representatives":s["known_representatives"]}))
