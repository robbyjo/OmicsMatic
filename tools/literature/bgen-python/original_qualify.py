#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the public CLI to direct, independently invoked original extension APIs."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
import platform
import sqlite3
import subprocess
import sys
from pathlib import Path

SOURCE = Path(__file__).resolve()
META = "Pseudovariants containing DeepRVAT gene impairment scores. One pseudovariant per gene."
GP = ["variant_id","sample_id","p11","p12","p22"]
SITE = ["variant_id","rsid","chromosome","position","allele1","allele2"]
EXAMPLE_SHA = "0e1c1e2b2e7a6859843d0e0e0c42ef65968720ebfe1c673d41640f0fcac698ca"
VCF_SHA = "56edb13c187d0038f5aafaed5082f154888bf3751275183d846ff21269c458cd"


def digest(path):
    with open(path,"rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def table(path, header, records):
    with open(path,"w",encoding="utf-8",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def readrows(path):
    with open(path,encoding="utf-8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def check(test,message):
    if not test:
        raise ValueError(message)


def upstream():
    """Reference calculations import no OmicsMatic code."""
    import numpy as np
    from bgen import BgenReader,BgenWriter
    kind, folder, result, *extra = sys.argv[2:]
    folder,result=Path(folder),Path(result)
    if kind=="inspect":
        max_var=int(extra[0])
        with BgenReader(str(folder), delay_parsing=True) as r:
            with result.open("w",encoding="utf-8") as stream:
                for v in itertools.islice(r,max_var):
                    value=np.asarray(v.probabilities,dtype="float64")
                    obj={"id":v.varid,"alleles":v.alleles,"chromosome":v.chrom,"position":v.pos,
                         "rsid":v.rsid,"ploidy":np.asarray(v.ploidy).tolist(),"phase":v.is_phased,
                         "probabilities": [[float(x) if np.isfinite(x) else None for x in row] for row in value]}
                    stream.write(json.dumps(obj,separators=(",",":"))+"\n")
        return
    if kind=="external":
        with BgenWriter(str(result),2) as writer:
            for i in range(3):
                writer.add_variant("v"+str(i),"rs"+str(i),"3",i+1,["A","C"],np.array([[1,0,0],[0,1,0]],dtype=float))
        return
    if kind=="complex":
        with BgenWriter(str(result),3,samples=["a","b","c"]) as writer:
            examples=[("haploid",["A","C"],[[1,0],[.5,.5],[0,1]],1,False),
                      ("phased",["A","C"],[[1,0,0,1],[.5,.5,.25,.75],[0,1,0,1]],2,True),
                      ("triallelic",["C","G","A"],[[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,.1,.1,.4,.4]],2,False)]
            for i,(name,alleles,arr,ploidy,phased) in enumerate(examples):
                writer.add_variant(name,name,"3",101+i,alleles,np.asarray(arr,dtype=float),ploidy=ploidy,phased=phased)
        return
    if kind=="study":
        data=list(readrows(folder/"scores.tsv"))
        ids=[r["sample_id"] for r in data]
        with BgenWriter(str(result),len(ids),samples=ids,metadata=META) as writer:
            for g in readrows(folder/"genes.tsv"):
                s=np.array([float(r[g["gene_id"]]) for r in data])
                name="pseudovariant_gene_"+g["ensembl_id"]
                writer.add_variant(name,name,g["chromosome"],int(g["end"])-int(g["start"]),
                                   ["A","C"],np.stack((s,np.zeros(s.shape),1-s),axis=1),ploidy=2,bit_depth=16)
        return
    codec,bits=extra
    samples=[r["sample_id"] for r in readrows(folder/"samples.tsv")]
    probabilities=iter(readrows(folder/"probabilities.tsv"))
    with BgenWriter(str(result),len(samples),samples=samples,compression=None if codec=="none" else codec) as writer:
        for site in readrows(folder/"variants.tsv"):
            block=list(itertools.islice(probabilities,len(samples)))
            p=np.array([[float(row[k]) if row[k]!="NA" else math.nan for k in GP[2:]] for row in block])
            writer.add_variant(site["variant_id"],site["rsid"],site["chromosome"],int(site["position"]),
                    [site["allele1"],site["allele2"]],p,ploidy=2,bit_depth=int(bits))


def independent():
    import numpy as np
    from bgen_reader import open_bgen
    from importlib.metadata import version
    source,export,result,max_var=sys.argv[2:]
    report=Path(result)
    count,largest=0,0.
    with open_bgen(source,metadata_filepath=report.with_suffix(".metafile"),verbose=False) as reader:
        rows=iter(readrows(Path(export)/"probabilities.tsv"))
        for i in range(min(int(max_var),reader.nvariants)):
            original=reader.read(index=(slice(None),slice(i,i+1)))[:,0,:]
            block=list(itertools.islice(rows,reader.nsamples))
            other=np.array([[float(p[k]) if p[k]!="NA" else np.nan for k in GP[2:]] for p in block])
            check(np.array_equal(np.isnan(original),np.isnan(other)),"Independent missingness differs")
            delta=np.abs(original-other)
            largest=max(largest,float(np.nanmax(delta,initial=0)))
            count+=len(block)
        check(next(rows,None) is None,"Independent row count")
    check(largest<2e-6,f"Independent reader probability difference {largest}")
    report.write_text(json.dumps({"bgen-reader":version("bgen-reader"),"cbgen":version("cbgen"),
          "variant_sample_rows":count,"max_abs_probability_difference":largest}),encoding="utf-8")


def plink_uncompressed(source,export,prefix):
    import shutil
    plink=shutil.which("plink2")
    check(plink,"Install PLINK 2 for the additional independent uncompressed BGEN dosage check")
    version=subprocess.check_output([plink,"--version"],text=True).splitlines()[0]
    cmd=[plink,"--bgen",str(source),"ref-first","--export","A","--out",str(prefix)]
    subprocess.run(cmd,check=True,capture_output=True)
    sites=list(readrows(export/"variants.tsv"))
    reference={(r["sample_id"],r["variant_id"]):r["allele1_dosage"] for r in readrows(export/"probabilities.tsv")}
    largest=0.; cells=0; missing=0
    for row in readrows(Path(str(prefix)+".raw")):
        for site in sites:
            forecast=reference[(row["IID"],site["variant_id"])]
            observed=row[site["rsid"]+"_"+site["allele1"]]
            check((observed=="NA")==(forecast=="NA"),"Independent PLINK uncompressed missingness")
            if observed=="NA":
                missing+=1
            else:
                largest=max(largest,abs(float(observed)-float(forecast)))
            cells+=1
    check(cells==len(reference) and largest<=1e-4,"Independent PLINK dosage differs")
    return {"version":version,"variant_sample_rows":cells,"missing":missing,"max_abs_first_allele_dosage_difference":largest}


def setup_inputs(folder):
    folder.mkdir()
    samples=["s4","s2","s1","s3","s5","s6"]
    table(folder/"samples.tsv",["sample_id"],([x] for x in samples))
    sites=[["v2","rs41","3",108,"A","G"],["v4","rs63","3",109,"C","T"]]
    table(folder/"variants.tsv",SITE,sites)
    values=[(1,0,0),(0,1,0),(0,0,1),(.3,.3,.4),(.124,.158,.718),("NA","NA","NA")]
    table(folder/"probabilities.tsv",GP,([site[0],sample,*values[(i+j)%len(values)]]
          for j,site in enumerate(sites) for i,sample in enumerate(samples)))
    table(folder/"genes.tsv",["gene_id","ensembl_id","chromosome","start","end"],
          [["g2","ENSG00000000002","3",5000,5200],["g1","ENSG00000000001","12",8101,8502]])
    table(folder/"scores.tsv",["sample_id","g2","g1"],[[s,v,1-v] for s,v in zip(samples,(0,1,.5,.12345,.7,.99))])
    return samples


def measured(folder,vcf):
    check(digest(vcf)==VCF_SHA,"Wrong measured VCF")
    folder.mkdir()
    sites,genotypes=[],[]
    with gzip.open(vcf,"rt") as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            fields=line.rstrip("\n").split("\t")
            if fields[0]=="#CHROM":
                samples=fields[9:]
                continue
            chrom,pos,site,ref,alt=fields[:5]
            if "," in alt or site=="." or any(r[0]==site for r in sites):
                continue
            gt_index=fields[8].split(":").index("GT")
            calls=[c.split(":")[gt_index].replace("|","/").split("/") for c in fields[9:]]
            if not all(len(gt)==2 and all(a in ("0","1") for a in gt) for gt in calls):
                continue
            dosages=[int(gt[0])+int(gt[1]) for gt in calls]
            freq=sum(dosages)/(2*len(samples))
            if min(freq,1-freq)<.1:
                continue
            sites.append((site,site,chrom,int(pos),ref,alt))
            genotypes.extend([site,sample,int(d==0),int(d==1),int(d==2)] for sample,d in zip(samples,dosages))
            if len(sites)==128:
                break
    check(len(sites)==128 and len(samples)==503,"Measured panel dimensions")
    table(folder/"samples.tsv",["sample_id"],([s] for s in samples))
    table(folder/"variants.tsv",SITE,sites)
    table(folder/"probabilities.tsv",GP,genotypes)
    return {"dataset":"1000 Genomes Phase 3 EUR, chr3 GRCh37, observed diploid GT as exact one-hot GP",
            "input_generation":"1796759243475323","vcf_sha256":VCF_SHA,"samples":len(samples),"variants":len(sites),
            "variant_sample_rows":len(genotypes),"genotype_state_counts":[sum(r[2+i] for r in genotypes) for i in range(3)]}


def index_rows(path):
    with sqlite3.connect(path) as conn:
        check(conn.execute("PRAGMA integrity_check").fetchone()==("ok",),"BGI integrity check failed")
        return conn.execute("SELECT chromosome,position,rsid,number_of_alleles,allele1,allele2,file_start_position,size_in_bytes FROM Variant ORDER BY file_start_position").fetchall()


def compare_read(export,ref):
    samples=[r["sample_id"] for r in readrows(export/"samples.tsv")]
    sites=list(readrows(export/"variants.tsv"))
    rows=iter(readrows(export/"probabilities.tsv"))
    checked,dosages=0,0
    with open(ref,encoding="utf8") as stream:
        for site,aline in zip(sites,stream,strict=True):
            v=json.loads(aline)
            check((site["variant_id"],site["rsid"],site["chromosome"],int(site["position"]),json.loads(site["alleles_json"]))==
                  (v["id"],v["rsid"],v["chromosome"],v["position"],v["alleles"]),"Original variant metadata differs")
            for sample,ploidy,expected in zip(samples,v["ploidy"],v["probabilities"],strict=True):
                row=next(rows)
                check((row["sample_id"],int(row["ploidy"]),int(row["phased"]),json.loads(row["probabilities_json"]))==
                     (sample,ploidy,int(v["phase"]),expected),"Decoded original probabilities differ")
                if not v["phase"] and len(v["alleles"])==2 and ploidy==2 and None not in expected:
                    a,b,c=expected
                    check(float(row["allele1_dosage"])==2*a+b and float(row["allele2_dosage"])==2*c+b,"Dosage orientation")
                    dosages+=1
                checked+=1
    check(next(rows,None) is None,"Extra exported rows")
    return {"variants":len(sites),"variant_sample_rows":checked,"exact_dosage_pairs":dosages}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--runtime",action="append",required=True,help="VERSION=absolute python path")
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--independent",type=Path,help="Optional bgen-reader 4.0.9/ cbgen environment")
    parser.add_argument("--example",type=Path,help="Published DeepRVAT teaching example")
    parser.add_argument("--measured-vcf",type=Path,help="Exact public 1000 Genomes panel")
    args=parser.parse_args()
    runtimes={v:str(Path(p).absolute()) for v,p in (r.split("=",1) for r in args.runtime)}
    jar=args.jar.absolute(); base=args.work.absolute(); base.mkdir()
    fixtures=base/"fixtures"; samples=setup_inputs(fixtures)
    check("1.11.0" in runtimes,"1.11.0 required for metadata reads")
    report={"platform":platform.platform(),"jar_sha256":digest(jar),"reference_driver_sha256":digest(SOURCE),
            "releases":{},"intentional_status":{}}
    def cli(ver,operation,result,options,code=0):
        command=["java","-jar",str(jar),"bgen-writer",operation,"--python",runtimes[ver],"--require-version",ver,"--out",str(result)]
        for key,value in options.items():
            command.extend(["--"+key,str(value)])
        proc=subprocess.run(command,capture_output=True,text=True,timeout=400)
        check(proc.returncode==code,f"{operation}: expected {code}, got {proc.returncode}: {proc.stderr[-900:]}")
        if code:
            msg=(result/"WARNINGS.md").read_text(encoding="utf-8")
            check(("SKIP3" if code==3 else "FAIL2") in msg and not (result/"data.bgen").exists() and not (result/"probabilities.tsv").exists(),"Missing warning or partial output")
        else:
            check(json.loads((result/"analysis-status.json").read_text())["exit_code"]==0,"Unexpected status")
    def reference(ver,kind,folder,result,*extra):
        subprocess.run([runtimes[ver],"-IB",str(SOURCE),"reference",kind,str(folder),str(result),*map(str,extra)],check=True)
    def original_reader(ver,bgen,dest,limit,indep=False):
        cli(ver,"read-original",dest,{"bgen":bgen,"max-variants":limit})
        ref=dest.parent/(dest.name+".reference.jsonl")
        reference(ver,"inspect",bgen,ref,limit)
        metrics=compare_read(dest,ref)
        if indep and args.independent:
            path=dest.parent/(dest.name+".independent.json")
            probe=subprocess.run([str(args.independent),"-IB",str(SOURCE),"independent",str(bgen),str(dest),str(path),str(limit)],capture_output=True,text=True)
            if probe.returncode==0:
                metrics["independent"]=json.loads(path.read_text())
            else:
                codec=json.loads((dest/"header.json").read_text())["compression"]
                check(codec is None and "Could not open genotype" in probe.stderr,probe.stderr[-1500:])
                metrics["independent"]={"bgen-reader":"4.0.9","cbgen":"1.0.6","status":"uncompressed read failed",
                        "message":probe.stderr.strip().splitlines()[-1]}
                metrics["independent_plink2"]=plink_uncompressed(bgen,dest,dest.parent/(dest.name+"-plink"))
        return metrics
    def writer(ver,source,result,codec="zstd",bits=8,study=False):
        direct=result.parent/(result.name+".direct.bgen")
        if study:
            cli(ver,"impairment-original",result,{"scores":source/"scores.tsv","genes":source/"genes.tsv"})
            reference(ver,"study",source,direct)
            check((result/"data.sample").read_text()=="ID_1 ID_2\n0 0\n"+"".join(f"{s} {s}\n" for s in samples),"Oxford sample sidecar")
        else:
            opts={k:source/(k+".tsv") for k in ("samples","variants","probabilities")}
            cli(ver,"write-original",result,{**opts,"compression":codec,"bits":bits})
            reference(ver,"write",source,direct,codec,bits)
        produced=result/"data.bgen"
        check(digest(produced)==digest(direct),"Direct original BGEN bytes differ")
        a=index_rows(result/"data.bgen.bgi")
        check(a==index_rows(str(direct)+".bgi"),"BGI Variant rows differ")
        return {"bgen_sha256":digest(produced),"direct_bgen_byte_equal":True,"identical_bgi_variant_rows":len(a)}
    for ver in runtimes:
        target=base/ver; target.mkdir()
        res=report["releases"][ver]={}
        res["general"]={}
        for codec,bits in (("none",5),("zlib",16),("zstd",8)):
            out=target/codec
            res["general"][codec]=writer(ver,fixtures,out,codec,bits)
            res["general"][codec]["reader"]=original_reader(ver,out/"data.bgen",target/(codec+"-read"),2,True)
        res["study"]=writer(ver,fixtures,target/"impairment",study=True)
        data=target/"impairment"/"data.bgen"
        metrics=original_reader("1.11.0",data,target/"study-modern-read",2,True)
        check(json.loads((target/"study-modern-read"/"header.json").read_text())["metadata"]==META,"Study metadata")
        res["study"]["modern_reader"]=metrics
        if ver in ("1.6.1","1.6.3"):
            cli(ver,"read-original",target/"historical-free-data-skip",{"bgen":data},3)
            report["intentional_status"][ver+"_free_data_reader"]="SKIP3, choose 1.11.0"
        extern=target/"external.bgen"; samplefile=target/"external.sample"
        reference(ver,"external",fixtures,extern)
        samplefile.write_text("ID_1 ID_2\n0 0\nfamily1 person1\nfamily2 person2\n",encoding="utf-8")
        chosen=target/"external-read"
        external_opts={"bgen":extern,"oxford-sample":samplefile,"start-variant":1,"max-variants":1}
        cli(ver,"read-original",chosen,external_opts)
        ext_samples=[r["sample_id"] for r in readrows(chosen/"samples.tsv")]
        ext_variants=list(readrows(chosen/"variants.tsv"))
        ext_prob=[json.loads(r["probabilities_json"]) for r in readrows(chosen/"probabilities.tsv")]
        check(ext_samples==["family1","family2"] and len(ext_variants)==1 and ext_variants[0]["variant_id"]=="v1"
              and int(ext_variants[0]["variant_index"])==1 and ext_prob==[[1,0,0],[0,1,0]],"External sample IDs, probabilities or slice changed")
        id_source=json.loads((chosen/"header.json").read_text())["sample_id_source"]
        if sys.platform=="win32" and ver in ("1.6.1","1.6.3"):
            check("fallback" in id_source and (chosen/"WARNINGS.md").exists(),"Missing historical Windows assignment provenance")
        res["external_oxford_sample_and_variant_range"]={"samples":2,"start_variant":1,"selected_variants":1,"variant_id":"v1","sample_id_source":id_source,"id_1":["family1","family2"],"id_2":["person1","person2"],"exported_ids":ext_samples}
        complex_path=target/"complex.bgen"
        reference(ver,"complex",fixtures,complex_path)
        res["haploid_phased_and_triallelic"]=original_reader(ver,complex_path,target/"complex-read",3)
    # Exercise ordinary valid but awkward GP tie; historical original encoding leaves a negative residual.
    ties=base/"ties"; ties.mkdir()
    for name in ("samples","variants"):
        (ties/(name+".tsv")).write_bytes((fixtures/(name+".tsv")).read_bytes())
    gp=list(readrows(fixtures/"probabilities.tsv"))
    for i,k in enumerate(GP[2:]):
        gp[0][k]=("0.5","0.5","0")[i]
    table(ties/"probabilities.tsv",GP,([r[k] for k in GP] for r in gp))
    for ver in runtimes:
        opts={k:ties/(k+".tsv") for k in ("samples","variants","probabilities")}
        code=0 if ver=="1.11.0" else 2
        case=base/ver/"tie"
        cli(ver,"write-original",case,{**opts,"bits":16},code)
        report["intentional_status"][ver+"_half_half_tie"]=("PASS" if code==0 else "FAIL2, negative implicit encoded probability")
    for i,k in enumerate(GP[2:]):
        gp[0][k]=("NA","0","NA")[i]
    table(ties/"probabilities.tsv",GP,([r[k] for k in GP] for r in gp))
    cli("1.11.0","write-original",base/"partial-missing",{k:ties/(k+".tsv") for k in ("samples","variants","probabilities")},2)
    report["intentional_status"]["partially_missing_general"]="FAIL2"
    bad=base/"missing-score.tsv"
    bad.write_text((fixtures/"scores.tsv").read_text().replace("s4\t0\t1","s4\tNA\t1"))
    cli("1.11.0","impairment-original",base/"missing-score",{"scores":bad,"genes":fixtures/"genes.tsv"},2)
    report["intentional_status"]["missing_impairment_score"]="FAIL2"
    if args.example:
        check(digest(args.example)==EXAMPLE_SHA,"Wrong public teaching example")
        report["released_synthetic_example"]=original_reader("1.11.0",args.example,base/"example-read",100,True)
        report["released_synthetic_example"]["source_sha256"]=EXAMPLE_SHA
    if args.measured_vcf:
        human=base/"measured-input"
        info=report["measured_genotypes"]=measured(human,args.measured_vcf)
        info["releases"]={}
        for ver in runtimes:
            dest=base/ver/"measured"
            item=info["releases"][ver]=writer(ver,human,dest,"zstd",16)
            item["reader"]=original_reader(ver,dest/"data.bgen",base/ver/"measured-read",128,True)
            for raw,decoded in zip(readrows(human/"probabilities.tsv"),readrows(base/ver/"measured-read"/"probabilities.tsv"),strict=True):
                check(all(float(raw[k])==float(decoded[k]) for k in GP[2:]),"Measured GT/GP differs")
    report["status"]="PASS"
    (base/"qualification.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"status":"PASS","platform":report["platform"],"releases":list(runtimes),"jar_sha256":digest(jar)}))


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="reference":
        upstream()
    elif len(sys.argv)>1 and sys.argv[1]=="independent":
        independent()
    else:
        main()
