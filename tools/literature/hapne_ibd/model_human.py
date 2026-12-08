"""Split measured CEU and FIN genotypes with HapNe's original per-arm helper and call hap-IBD."""
from concurrent.futures import ThreadPoolExecutor
from configparser import ConfigParser
import argparse,csv,gzip,hashlib,json,os,subprocess,zipfile
from pathlib import Path
from hapne.convert.tools import split_vcf_in_parallel
from hapne.ibd import build_hist_in_parallel

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--caller",type=Path,required=True)
    a=p.parse_args();ref=a.root/"ref"
    allarms=list(csv.DictReader((ref/"regions_grch37.txt").open(),delimiter="\t"))
    arms=[(i,row) for i,row in enumerate(allarms) if row["CHR"] in {"19","21","22"}]
    with zipfile.ZipFile(ref/"map.zip") as z:
        for chrom in ("19","21","22"):
            name=f"plink.chr{chrom}.GRCh37.map"
            (ref/name).write_bytes(z.read(name))
    accession={}
    for pop in ("CEU","FIN"):
        base=a.root/pop
        for d in [base/"VCF",base/"IBD",base/"HIST"]: d.mkdir(parents=True,exist_ok=True)
        ids=(ref/(pop+".keep")).read_text().splitlines()
        assert len(set(ids))==99
        keep=base/"keep.plink";keep.write_text("".join("0\t"+iid+"\n" for iid in ids))
        def call(job):
            idx,arm=job;chrom=arm["CHR"];name=arm["NAME"]
            split_vcf_in_parallel(idx,str(ref/("chr"+chrom)),str(base/"VCF"),str(keep),"grch37",1)
            vcf=base/"VCF"/(name+".vcf.gz"); assert vcf.stat().st_size>10000
            output=base/"IBD"/name
            subprocess.run(["java","-Xmx1800m","-jar",str(a.caller),"gt="+str(vcf),"map="+str(ref/f"plink.chr{chrom}.GRCh37.map"),"nthreads=1","out="+str(output)],check=True,stdout=subprocess.DEVNULL)
            config=ConfigParser()
            config["CONFIG"]={"output_folder":str(base),"population_name":pop,"method":"ibd","genome_build":"grch37",
                               "column_cm_length":"8","ibd_files":str(base/"IBD"),"hist_files":str(base/"HIST")}
            build_hist_in_parallel(idx,config)
            hist=base/"HIST"/(name+".ibd.hist")
            assert hist.is_file()
            with gzip.open(str(output)+".ibd.gz","rt") as f:count=sum(1 for _ in f)
            return dict(region=name,source_index=idx,called_segments=count,
                        source_hist_sha256=hashlib.sha256(hist.read_bytes()).hexdigest())
        with ThreadPoolExecutor(max_workers=2) as pool: accession[pop]=list(pool.map(call,arms))
    with (ref/"four-arms.tsv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(allarms[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(row for _,row in arms)
    (a.root/"human-calls.json").write_text(json.dumps(accession,indent=2)+"\n")
if __name__=="__main__":main()
