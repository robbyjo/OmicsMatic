"""Fit real SAIGE step-1 nulls for the public LDLR cohort using common SNPs away from chromosome 19."""
import argparse,csv,concurrent.futures,gzip,hashlib,json,os,shutil,subprocess,urllib.request
from pathlib import Path

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--runtime",type=Path,default=Path.home()/".local/opt/omicsmatic/rareeffect/1.5.2");a.add_argument("--input-root",type=Path,help="Directory holding expression/ and binary/ source sample, locus and LDLR group files");a.add_argument("--reference-panel",type=Path,help="Directory with restored common.vcf.gz and sources.json");args=a.parse_args()
    r=args.root.resolve(); p=r/"fixtures"/"grm";p.mkdir(parents=True,exist_ok=True);out=p/"common.vcf.gz"
    if args.input_root:
        for name in ("expression","binary"):
            d=r/"measured"/name;d.mkdir(parents=True,exist_ok=True)
            for f in ["samples.tsv","LDLR.group","locus.bed","locus.bim","locus.fam"]:
                shutil.copyfile(args.input_root/name/f,d/f)
        d=r/"measured"/"binary"
        with (d/"samples.tsv").open() as inp:
            table=list(csv.DictReader(inp,delimiter="\t"))
        pops=sorted({v["population"] for v in table})[1:]
        with (d/"null-phenotype.tsv").open("w") as out_pheno:
            w=csv.writer(out_pheno,delimiter="\t",lineterminator="\n");w.writerow(["sample_id","phenotype"]+pops)
            for v in table:w.writerow([v["sample_id"],v["phenotype"]]+[int(v["population"]==q) for q in pops])
    def region(c):
        fname="ALL.chr"+str(c)+".phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
        url="https://1000genomes.s3.amazonaws.com/release/20130502/"+fname
        with urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=45) as q:etag=q.headers["ETag"]
        source=subprocess.Popen(["tabix","-h",url,str(c)+":20000000-20500000"],cwd=p,stdout=subprocess.PIPE,text=True)
        last=0;rows=[];head=None
        for line in source.stdout:
            if line.startswith("#CHROM"):head=line.rstrip("\n").split("\t");continue
            if line.startswith("#"):continue
            x=line.rstrip("\n").split("\t");pos=int(x[1])
            if pos-last<12000 or x[6]!="PASS" or len(x[3])!=1 or len(x[4])!=1:continue
            gt=[t.split(":",1)[0] for t in x[9:]]
            if any(t not in ("0|0","1|0","0|1","1|1","0/0","1/0","0/1","1/1") for t in gt):continue
            af=sum(q.count("1") for q in gt)/(2*len(gt))
            if not (0.1<=af<=0.9):continue
            rows.append("\t".join([x[0],x[1],x[0]+":"+x[1]+":"+x[3]+":"+x[4],x[3],x[4],".","PASS",".","GT",*gt])+"\n");last=pos
        if source.wait() or not rows or head is None:raise RuntimeError(url)
        return head,rows,dict(url=url,etag=etag,region=str(c)+":20000000-20500000",selected=len(rows))
    if args.reference_panel:
        for name in ["common.vcf.gz","sources.json"]:
            src=(args.reference_panel/name).resolve()
            if src!=(p/name).resolve():shutil.copyfile(src,p/name)
        assert hashlib.sha256(out.read_bytes()).hexdigest()=="6ab5cb584b226358799b36a659038b83ed5af5f4758ba35ce969aa22954f6416"
    else:
        with concurrent.futures.ThreadPoolExecutor(4) as ex:regions=list(ex.map(region,[1,2,3,4,5,6,7,8,9,10]))
        header=regions[0][0];assert len(header)==2513 and all(g[0]==header for g in regions)
        with out.open("wb") as raw,gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as f:
            f.write(b'##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write(("\t".join(header)+"\n").encode())
            for _,rows,_ in regions:
                for line in rows:f.write(line.encode())
        (p/"sources.json").write_text(json.dumps(dict(regions=[z[2] for z in regions],samples=len(header)-9,selected=sum(len(v[1]) for v in regions),sha256=hashlib.sha256(out.read_bytes()).hexdigest()),indent=2)+"\n")
    subprocess.run(["plink2","--vcf",out,"--double-id","--make-bed","--out",p/"common"],stdout=subprocess.DEVNULL,check=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    for name in ("expression","binary"):
        d=r/"measured"/name;data=d/("samples.tsv" if name=="expression" else "null-phenotype.tsv")
        header=data.open().readline().strip().split("\t");covars=",".join(header[2:])
        cmd=[args.runtime/"bin/Rscript","--vanilla",args.runtime/"extdata/step1_fitNULLGLMM.R","--plinkFile="+str(p/"common"),
             "--phenoFile="+str(data),"--phenoCol=phenotype","--sampleIDColinphenoFile=sample_id","--traitType="+("quantitative" if name=="expression" else "binary"),
             "--covarColList="+covars,"--outputPrefix="+str(d/"model"),"--LOCO=FALSE","--skipVarianceRatioEstimation=TRUE","--nThreads=1","--IsOverwriteVarianceRatioFile=TRUE"]
        with (d/"null-fit.log").open("wb") as f:
            run=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
        if run.returncode or not (d/"model.rda").exists():raise RuntimeError((name,(d/"null-fit.log").read_text()[-950:]))
if __name__=="__main__":main()
