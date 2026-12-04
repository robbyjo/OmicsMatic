"""Build an auditable GRCh37 validation panel from public MetS summary statistics and 1000 Genomes Phase 3."""
import argparse,csv,gzip,hashlib,io,json,time,urllib.request as U
from pathlib import Path

BASE="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90444001-GCST90445000/"
VCF="https://1000genomes.s3.amazonaws.com/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz"

def fetch(url, size=None):
    request=U.Request(url,headers={"Range":f"bytes=0-{size-1}"} if size else {})
    for attempt in range(3):
        try:
            with U.urlopen(request,timeout=45) as response:
                data=response.read(size)
                if size and len(data)!=size:raise IOError("Incomplete range from "+url)
                return data
        except OSError:
            if attempt==2:raise
            time.sleep(1+attempt)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);a=p.parse_args()
    root=a.out.resolve();root.mkdir(parents=True,exist_ok=False)
    ids=["GCST90444487","GCST90444488"]; positions=set(); origins={}
    for acc in ids:
        url=BASE+acc+"/"+acc+".tsv"
        data=fetch(url,131072)
        origins[acc]=dict(url=url,range_bytes="0-131071",range_sha256=hashlib.sha256(data).hexdigest())
        meta_url=url+"-meta.yaml"
        meta=fetch(meta_url);(root/(acc+"-meta.yaml")).write_bytes(meta)
        assert b"genome_assembly: GRCh37" in meta
        rows=list(csv.DictReader(io.StringIO(data[:data.rfind(b"\n")+1].decode()),delimiter="\t"))[:900]
        with (root/(acc+".tsv")).open("w") as f:
            f.write("id\tchr\tpos\tea\toa\tbeta\tse\tp\teaf\n")
            for r in rows:
                assert r["chromosome"]=="1"
                positions.add(int(r["base_pair_location"]))
                fields=["rs_id","chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","p_value","effect_allele_frequency"]
                f.write("\t".join(r[k] for k in fields)+"\n")
        origins[acc].update(rows=len(rows),metadata_url=meta_url)
    region=f"1:{min(positions)}-{max(positions)}"
    raw=fetch(VCF,4*1024*1024)
    maxpos=max(positions);covered=False
    with (root/"reference.tsv").open("w") as f, gzip.GzipFile(fileobj=io.BytesIO(raw)) as vcf:
        f.write("chr\tpos\ta1\ta2\taf\n")
        for line in vcf:
            if line.startswith(b"#"):continue
            chrom,pos,_,ref,alts,_,_,info=line.decode().rstrip().split("\t",7);pos=int(pos)
            if chrom!="1" or pos>maxpos:
                covered=True;break
            if pos not in positions:continue
            freq=next((x[7:] for x in info.split(";") if x.startswith("EUR_AF=")), ".")
            alleles=alts.split(",");freqs=freq.split(",")
            if freqs==["."]:freqs=freqs*len(alleles)
            assert len(alleles)==len(freqs)
            for alt,af in zip(alleles,freqs):f.write(f"1\t{pos}\t{alt}\t{ref}\t{af}\n")
    assert covered, "Downloaded reference range did not cover all study sites"
    origins["reference"]=dict(url=VCF,region=region,range_sha256=hashlib.sha256(raw).hexdigest(),range_bytes=len(raw),
        field="EUR_AF (alternate allele frequency)",reference_sites="Only submitted study positions")
    (root/"origins.json").write_text(json.dumps(origins,indent=2)+"\n")
    (root/"studies.tsv").write_text("study\tinput\treference\tbuild\treference_build\tn\n"+
       "MetS87\tGCST90444487.tsv\treference.tsv\tGRCh37\tGRCh37\t1384348\n"+
       "MetS88\tGCST90444488.tsv\treference.tsv\tGRCh37\tGRCh37\t1252787\n")
    print(region,len(positions),"unique study positions")

if __name__=="__main__":main()
