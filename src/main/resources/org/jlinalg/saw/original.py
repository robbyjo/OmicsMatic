"""Run the release-pinned STOmics SAW 7 spatial transcriptomics stages on supplied files."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def file(path):
    path=Path(path).absolute()
    if not path.is_file():
        raise FileNotFoundError(f"Required input or runtime file is unavailable: {path}")
    return path


def existing_output(path):
    if not path.is_file() or path.stat().st_size==0:
        raise ValueError(f"Original SAW produced no usable {path.name}. Inspect runtime.log.")
    return path


def positive(value, key):
    if not re.fullmatch(r"[1-9][0-9]*",str(value)):
        raise ValueError("Supply a positive integer for "+key)
    return int(value)


class Runner:
    def __init__(self,job):
        self.opt=job["options"]
        self.release=self.opt.get("release","7.0.1")
        meta=json.loads(file(job.get("release",Path(__file__).with_name("release.json"))).read_text())
        if self.release!="7.0.1":
            raise FileNotFoundError("The historical 07.0.0 image listed in the v7.0 manual is unavailable from the official registry. Select --release 7.0.1 for the separately verified original patch release.")
        if not self.opt.get("runtime-dir"):
            raise FileNotFoundError("Restore the official SAW image and provide its installation with --runtime-dir.")
        rt=Path(self.opt["runtime-dir"]).resolve()
        self.launcher=file(rt/"bin/exec")
        self.manifest=meta["manifest_sha256"]
        if sha(file(rt/"docker-manifest.json"))!=self.manifest:
            raise ValueError("The installed OCI manifest differs from the qualified SAW release")
        observed=json.loads(file(rt/"OCI.json").read_text())
        if observed.get("manifest_sha256")!=self.manifest or observed.get("tag")!="07.0.1":
            raise ValueError("The installed SAW runtime descriptor differs from the qualified release")
        for name,digest in meta["runtime_files"].items():
            if sha(file(rt/name))!=digest:
                raise ValueError("Pinned SAW runtime component differs: "+name)
        self.scratch=Path(job["scratch"]).absolute()/"saw-original"
        self.scratch.mkdir()
        self.stage=Path(job["stage"])
        self.products=Path(job["products"])
        self.inputs={}
        self.commands={}
        self.outputs={}
        self.warnings=[]
        self.threads=positive(self.opt.get("threads","4"),"--threads")
        self.binds=set()

    def stage_input(self, option, name):
        src=file(self.opt[option])
        dest=self.scratch/name
        dest.symlink_to(src.resolve())
        self.binds.add(str(src.resolve().parent))
        self.inputs[option]=(src,stamp(src))
        return name

    def run(self, stage, args, outputs, capture=None):
        log=self.scratch/(stage+".log")
        stdout=self.scratch/capture if capture else log
        env={**os.environ,"SAW_BIND_PATHS":json.dumps(sorted(self.binds)),
             "SAW_TMPDIR":str(self.scratch/"tmp"),"HDF5_USE_FILE_LOCKING":"FALSE",
             **{k:str(self.threads) for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")}}
        with log.open("wb") as errors:
            if capture:
                with stdout.open("wb") as result:
                    proc=subprocess.run([self.launcher,*args],cwd=self.scratch,env=env,stdout=result,stderr=errors)
            else:
                proc=subprocess.run([self.launcher,*args],cwd=self.scratch,env=env,stdout=errors,stderr=subprocess.STDOUT)
        print(f"Original {stage} exit {proc.returncode}",flush=True)
        with log.open("rb") as src:
            shutil.copyfileobj(src,sys.stdout.buffer)
        if proc.returncode:
            with log.open("rb") as src:
                src.seek(max(0,log.stat().st_size-1200))
                tail=src.read().decode(errors="replace").strip()
            if stage=="cellCorrect" and "n_jobs == 0" in tail:
                tail += " Use a larger spatial region, or --adjust false if unadjusted cell counts meet your analysis requirements."
            raise ValueError(f"Upstream {stage} exited {proc.returncode}: {tail}")
        for name in outputs:existing_output(self.scratch/name)
        self.commands[stage]={"program":args[0],"argv":args[1:],"exit":proc.returncode,
                              "required_outputs":outputs}

    def bins(self):
        values=[positive(x,"--bins") for x in self.opt.get("bins","1,5,10,20,50,100,150,200").split(",")]
        if len(set(values))!=len(values):raise ValueError("Supply distinct bin sizes")
        return values

    def bin_expression(self, inp, output):
        values=self.bins()
        self.run("cellCut-bgef",["cellCut","bgef","-i",inp,"-o",output,"-O","Transcriptomics",
                 "-b",",".join(map(str,values)),"-t",str(self.threads)],[output])
        self.checked_hdf(output,["/geneExp/bin"+str(n)+"/expression" for n in values])
        self.outputs[output]=output

    def checked_hdf(self, name, groups):
        path=self.scratch/name
        with existing_output(path).open("rb") as f:
            if f.read(8)!=b"\x89HDF\r\n\x1a\n":raise ValueError("Invalid original HDF5 output: "+name)
        tag="inspect-"+path.name
        self.run(tag,["h5dump","-n",name],[],capture=tag+".txt")
        entries={l.strip().split()[-1] for l in (self.scratch/(tag+".txt")).read_text().splitlines() if l.strip()}
        if set(groups)-entries:raise ValueError("Missing upstream HDF5 data: "+str(sorted(set(groups)-entries)))

    def chip(self):
        chip=self.opt.get("chip","")
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",chip):
            raise ValueError("Provide the actual chip serial number using letters, digits, underscores or hyphens")
        return chip

    def count(self, bam):
        ann=self.stage_input("annotation","annotation.gtf")
        files=["annotated.bam","count-summary.tsv","raw.gef","saturation.tsv"]
        self.run("count",["count","-i",bam,"-o",files[0],"-a",ann,"-s",files[1],"-e",files[2],
                 "--sat_file",files[3],"--umi_on","--umi_len","10","--save_lq","--save_dup","--sn",
                 self.chip(),"-c",str(self.threads)],files)
        self.checked_hdf("raw.gef",["/geneExp/bin1/expression","/geneExp/bin1/gene"])
        self.outputs.update({n:n for n in files})

    def map_count(self):
        index=Path(self.opt["index"]).resolve()
        for name in ("Genome","SA","SAindex","genomeParameters.txt"):
            file(index/name)
        for p in sorted(index.iterdir()):
            if p.is_file():
                self.inputs["index/"+p.name]=(p,stamp(p))
                self.binds.add(str(p.resolve().parent))
        self.binds.add(str(index))
        (self.scratch/"index").symlink_to(index,target_is_directory=True)
        mask=self.stage_input("mask",self.chip()+".barcodeToPos.h5")
        r1=self.stage_input("read1","read1.fq.gz")
        r2=self.stage_input("read2","read2.fq.gz")
        if self.inputs["read1"][0].samefile(self.inputs["read2"][0]):raise ValueError("Provide different paired FASTQ mates")
        size=max(1,math.ceil((index/"Genome").stat().st_blocks*512/(1<<30)))
        self.run("CIDCount",["CIDCount","-i",mask,"-s",self.opt.get("species","mouse"),"-g",str(size)],
                 ["CIDCount.txt"],capture="CIDCount.txt")
        cid=(self.scratch/"CIDCount.txt").read_text().splitlines()[0].strip()
        if not cid.isdigit() or int(cid)==0:raise ValueError("CIDCount did not report a positive CID inventory")
        params=["in="+mask,"in1="+r1,"in2="+r2,"barcodeReadsCount=barcode-reads-counts.tsv",
                "barcodeStart=0","barcodeLen=25","umiStart=25","umiLen=10","mismatch=1",
                "bcNum="+cid,"polyAnum=15","mismatchInPolyA=2"]
        remove=self.opt.get("rrna-remove","false").lower()
        if remove not in ("true","false"):raise ValueError("--rrna-remove must be true or false")
        if remove=="true":
            params.append("rRNAremove")
            self.warnings.append("rRNA filtering requires compatible _rRNA reference sequences in the supplied index.")
        (self.scratch/"lane.bcPara").write_text("\n".join(params)+"\n")
        bam="lane.Aligned.sortedByCoord.out.bam"
        self.run("mapping",["mapping","--outSAMattributes","spatial","--outSAMtype","BAM","SortedByCoordinate",
                 "--genomeDir","index","--runThreadN",str(self.threads),"--outFileNamePrefix","lane.",
                 "--sysShell","/bin/bash","--stParaFile","lane.bcPara","--readNameSeparator",'"','"',
                 "--limitBAMsortRAM","63168332971","--limitOutSJcollapsed","10000000",
                 "--limitIObufferSize=280000000","--outBAMsortingBinsN","50","--outSAMmultNmax","1"],
                 [bam,"lane.Log.final.out","lane.CIDMap.stat","barcode-reads-counts.tsv"])
        self.outputs.update({bam:"mapped.bam","barcode-reads-counts.tsv":"barcode-reads-counts.tsv",
             "lane.Log.final.out":"mapping-summary.txt","lane.CIDMap.stat":"cid-stats.txt","CIDCount.txt":"CIDCount.txt"})
        self.count(bam)

    def tissue(self):
        chip=self.chip()
        gef=self.stage_input("input",chip+".raw.gef")
        dnb=[]
        if "dnb" in self.opt:
            dnb=["--dnbfile",self.stage_input("dnb","barcode-reads-counts.tsv")]
        else:
            self.warnings.append("The original DNB read-count table was omitted. Treat read-based tissue-area totals and fractions as unavailable even when tissueCut prints zero. Supply --dnb from the matching mapping run to compute them.")
        mask=["-s",self.stage_input("tissue-mask","registered-tissue-mask.tif")] if "tissue-mask" in self.opt else []
        (self.scratch/"tissue").mkdir()
        out="tissue/"+chip+".tissue.gef"
        self.run("tissueCut",["tissueCut","-i",gef,*dnb,*mask,"--sn",chip,"-O","Transcriptomics",
                 "-d","-t",str(self.threads),"-o","tissue"],[out])
        self.checked_hdf(out,["/geneExp/bin1/expression"])
        self.outputs[out]="tissue.gef"
        self.outputs["tissue/tissuecut.stat"]="tissuecut.stat"
        # Original expression-based tissueCut supplies its detected mask, while stain-based runs use the caller's mask.
        detected=self.scratch/"tissue/bin1_img_tissue_cut.tif"
        if detected.exists():self.outputs["tissue/bin1_img_tissue_cut.tif"]="detected-tissue-mask.tif"
        self.bin_expression(out,"tissue-bins.gef")

    def cells(self):
        gef=self.stage_input("input","specimen.raw.gef")
        mask=self.stage_input("cell-mask","specimen_mask.tif")
        self.run("cellCut-cgef",["cellCut","cgef","-i",gef,"-m",mask,"-o","cellbin.gef"],["cellbin.gef"])
        self.checked_hdf("cellbin.gef",["/cellBin/cell","/cellBin/gene","/cellBin/cellExp"])
        self.outputs["cellbin.gef"]="cellbin.gef"
        adjust=self.opt.get("adjust","true").lower()
        if adjust not in ("true","false"):
            raise ValueError("--adjust must be true or false")
        if adjust=="false":
            self.warnings.append("Unadjusted cell GEF requested. The original 10-pixel correction step was omitted.")
            return
        (self.scratch/"correct").mkdir()
        self.run("cellCorrect",["cellCorrect","-i",gef,"-m",mask,"-d","10","-o","correct"],[])
        adjusted=list((self.scratch/"correct").glob("*.adjusted.cellbin.gef"))
        if len(adjusted)!=1:raise ValueError("cellCorrect did not produce one adjusted cellbin GEF")
        name=str(adjusted[0].relative_to(self.scratch))
        self.checked_hdf(name,["/cellBin/cell","/cellBin/gene","/cellBin/cellExp"])
        self.outputs.update({"cellbin.gef":"cellbin.gef",name:"adjusted.cellbin.gef"})

    def register(self):
        # Original register infers slide/stain metadata from the supplied IPR and microscope tiles.
        for option in ("ipr","tiles"):
            name=Path(self.opt[option]).name
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",name):
                raise ValueError("Supply a simple vendor basename for --"+option)
        ipr=self.stage_input("ipr",Path(self.opt["ipr"]).name)
        tiles=self.stage_input("tiles",Path(self.opt["tiles"]).name)
        with tarfile.open(self.scratch/tiles,"r|*") as archive:
            for member in archive:
                path=Path(member.name)
                if path.is_absolute() or ".." in path.parts or not (member.isfile() or member.isdir()):
                    raise ValueError("Unexpected entry in microscope tile archive; supply the original regular-file image archive")
        gef=self.stage_input("input","expression.gef")
        target=self.scratch/"registration"
        target.mkdir()
        self.run("register",["register","-i",tiles,"-c",ipr,"-v",gef,"-w","False","--core",str(self.threads),
                             "-o","registration"],[])
        def one(pattern,description):
            matches=sorted(target.glob(pattern))
            if len(matches)!=1:
                raise ValueError("Expected one "+description+" for the registered single-stain slide; found "+str(len(matches)))
            return str(matches[0].relative_to(self.scratch))
        record=one("*.ipr","registered IPR")
        self.run("imageTools-ipr2img",["imageTools","ipr2img","-i",tiles,"-c",record,"-d","tissue","-r","True",
                                       "-o","registration"],[])
        image=one("*_regist.tif","chip-aligned registered stain image")
        mask=one("*_tissue_cut.tif","registered tissue mask")
        check = (
            "import h5py,sys,tifffile; "
            "h=h5py.File(sys.argv[1]); "
            "shapes=[tuple(v['Register'].attrs['MatrixShape']) for v in h.values() "
            "if isinstance(v,h5py.Group) and 'Register' in v and 'MatrixShape' in v['Register'].attrs]; "
            "a=tifffile.TiffFile(sys.argv[2]); b=tifffile.TiffFile(sys.argv[3]); "
            "s=a.series[0].shape[:2]; m=b.series[0].shape; "
            "print('IPR matrix dimensions, registered image and tissue mask:',shapes,s,m); "
            "sys.exit(0 if shapes==[m] and s==m else 2)"
        )
        self.run("verify-registration-shape",["python3","-c",check,record,image,mask],[])
        self.outputs.update({record:"registered.ipr",image:"registered-image.tif",mask:"registered-tissue-mask.tif"})

    def execute(self, op):
        if op=="count-original":self.count(self.stage_input("bam","input.bam"))
        elif op=="map-count-original":self.map_count()
        elif op=="bin-original":
            with file(self.opt["input"]).open("rb") as f:magic=f.read(8)
            ext="gef" if magic==b"\x89HDF\r\n\x1a\n" else "gem.gz" if magic.startswith(b"\x1f\x8b") else "gem"
            if ext!="gef":
                self.warnings.append("Original geftools can emit a subnormal gef_area for a GEM without an area measurement. Use a measured tissue area for area-based calculations. The original may reorder per-gene records; match molecule and exon counts by gene and coordinates.")
            self.bin_expression(self.stage_input("input","input."+ext),"bins.gef")
        elif op=="register-original":self.register()
        elif op=="segment-original":
            image = self.stage_input("image","registered.tif")
            shutil.copyfile(Path(__file__).with_name("segment.py"),self.scratch/"segment.py")
            self.run("CellSegmentation",["python3","segment.py",image,"cell-mask.tif",str(self.threads)],["cell-mask.tif"])
            self.outputs["cell-mask.tif"]="cell-mask.tif"
        elif op=="tissue-original":self.tissue()
        elif op=="cells-original":self.cells()
        else:raise ValueError("Unknown original SAW operation: "+op)
        for key,(path,old) in self.inputs.items():
            if stamp(path)!=old:raise ValueError("Input changed during analysis: "+key)
        products={}
        for source,dest in self.outputs.items():
            path=existing_output(self.scratch/source)
            if path.is_symlink():raise ValueError("Unexpected original output symlink: "+source)
            target=self.products/dest
            if target.exists():raise FileExistsError("Refusing to replace product "+dest)
            shutil.move(path,target)
            products[dest]={"bytes":target.stat().st_size,"sha256":sha(target)}
        return {"operation":op,"release":self.release,"image_manifest_sha256":self.manifest,"stages":self.commands,
                "products":products,"warnings":self.warnings}


def stamp(path):
    st=path.stat()
    return st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns


if __name__=="__main__":
    job=json.loads(Path(sys.argv[1]).read_text())
    stage=Path(job["stage"])
    try:
        result=Runner(job).execute(job["operation"])
        (stage/"original-result.json").write_text(json.dumps(result,indent=2)+"\n")
    except (OSError,ValueError,KeyError,IndexError,subprocess.SubprocessError,tarfile.TarError) as exc:
        (stage/"runtime-error.txt").write_text(str(exc)+"\n")
        print(str(exc),file=sys.stderr)
        sys.exit(3 if isinstance(exc,FileNotFoundError) else 2)
