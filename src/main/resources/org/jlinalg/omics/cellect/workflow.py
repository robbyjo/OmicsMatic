"""Run the CELLECT 1.3.0 original annotation rules and its pinned LDSC fork."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

VERSION = "1.3.0"
COMMIT = "01fbc33df0be0ea2d2a7ca04f5ce470a6de33931"
LDSC = "d869cfd1e9fe1abc03b65c00b8a672bd530d0617"
TAILS = (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50")


class Unavailable(Exception):
    pass


def need(path):
    if path is None or not Path(path).is_file():
        raise Unavailable("Restore required CELLECT input or original runtime file: " + str(path))
    return Path(path).resolve()


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else path.open(encoding="utf-8")


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def call(command, work, name, env):
    log = work/(name+".log")
    with log.open("wb") as stream:
        proc = subprocess.run([str(t) for t in command], cwd=work, env=env, stdout=stream, stderr=subprocess.STDOUT)
    if proc.returncode:
        with log.open("rb") as f:
            f.seek(max(0, log.stat().st_size-1800)); text=f.read().decode("utf-8","replace")
        raise ValueError(name + " failed in original runtime (exit " + str(proc.returncode) + "). " + text[-1300:].strip())


def original_rule(runtime, name, work, inputs, params, outputs, env):
    script = need(runtime/"CELLECT"/"scripts"/(name+".py"))
    args = {"input":inputs, "params":params, "output":outputs, "log":str(work/(name+".source.log"))}
    request = work/(name+".json")
    request.write_text(json.dumps(args, default=str))
    call([runtime/"annotation-python/bin/python", Path(__file__).resolve(), "_original-rule", script, request],work,name,env)


def specificity(path):
    with read_text(path) as f:
        reader = csv.reader(f)
        header = next(reader, [])
        if len(header)<2 or header[0]!="gene" or len(set(header))!=len(header):
            raise ValueError("Supply a CELLECT CSV headed gene plus unique cell-type names.")
        labels=header[1:]
        for name in labels:
            if not name or any(c.isspace() for c in name) or "__" in name or any(c in name for c in "/\\\0\r\n\t"):
                raise ValueError("Original filename-derived cell types must be unique safe labels without '__', slashes or control characters.")
        genes=set()
        duplicates=0
        for row in reader:
            if len(row)!=len(header) or not row[0]:
                raise ValueError("Supply one complete specificity row with a nonempty gene identifier.")
            duplicates += row[0] in genes
            genes.add(row[0])
            if any(not math.isfinite(float(v)) for v in row[1:]):
                raise ValueError("Supply finite numeric expression specificities.")
    if not genes:
        raise ValueError("No specificity genes were supplied.")
    return labels, ([str(duplicates)+" repeated specificity gene rows; upstream uses the last value per gene. Verify these entries before interpretation."] if duplicates else [])


def paths(args, chrom):
    ref=args.reference
    def find(explicit, suffix):
        return need(explicit or (ref/suffix if ref else None))
    return (find(args.bim, "data/ldsc/1000G_EUR_Phase3_plink/1000G.EUR.QC.%d.bim"%chrom),
            find(args.gene_coordinates, "data/shared/gene_coordinates.GRCh37.ensembl_v91.txt"),
            find(args.chrom_sizes, "data/ldsc/GRCh37-chr-sizes.txt"))


def validate_labels(labels):
    if not isinstance(labels, list) or not labels or len(set(labels)) != len(labels):
        raise ValueError("Expected nonempty unique cell-type labels.")
    for label in labels:
        if not isinstance(label, str) or not label or "__" in label or any(c.isspace() or c in "/\\\\\\0" for c in label):
            raise ValueError("Use cell-type labels without whitespace, slashes, NUL or '__'.")


def reference_hashes(args, chrom):
    bim, coordinates, sizes = paths(args, chrom)
    root = args.reference
    prefix = root / ("data/ldsc/1000G_EUR_Phase3_plink/1000G.EUR.QC.%d" % chrom)
    files = {"bim": bim, "gene_coordinates": coordinates, "chrom_sizes": sizes,
             "bed": need(Path(str(prefix) + ".bed")), "fam": need(Path(str(prefix) + ".fam")),
             "print_snps": need(root / "data/ldsc/print_snps.txt")}
    return {key: sha(path) for key, path in files.items()}


def product(path):
    if not path.is_file():
        raise ValueError("The original runtime did not produce " + path.name + ". Inspect the original program log and inputs.")
    return path


def runtime_environment(runtime):
    required=("annotation-python/bin/python","annotation-python/bin/bedtools","annotation-python/bin/bedops",
              "annotation-python/bin/bedmap","ldsc-python/bin/python","ldsc/ldsc.py",
              "CELLECT/scripts/make_annot_from_geneset_all_chr_snake.py")
    for item in required:
        need(runtime/item)
    metadata=need(runtime/"RUNTIME.json")
    record=json.loads(metadata.read_text())
    if record.get("cellect_commit")!=COMMIT or record.get("ldsc_commit")!=LDSC:
        raise ValueError("Use an integrity-verified CELLECT 1.3.0 runtime. Run tools/literature/cellect/install_cpu.py.")
    for key,digest in record["upstream_files_sha256"].items():
        if sha(need(runtime/key))!=digest:
            raise ValueError("Changed original runtime source: "+key+". Restore the pinned runtime.")
    return dict(os.environ, PATH=str(runtime/"annotation-python/bin")+os.pathsep+os.environ.get("PATH",""),
                OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONNOUSERSITE="1")


def annotations(args, chrom, labels, work, env):
    runtime=args.runtime
    bim,coords,sizes=paths(args,chrom)
    w=args.window_kb
    original_rule(runtime,"format_and_map_snake",work,{"gene_coords":coords,"chr_sizes":sizes},
                  {"windowsize_kb":w,"bed_out_dir":work}, {},env)
    genes=work/("genes_plus_%dkb.%d.bed"%(w,chrom))
    if not genes.exists() or not genes.stat().st_size:
        raise ValueError("Original coordinate formatter found no genes for chromosome "+str(chrom)+". Check assembly and chromosome labels.")
    part=work/"partition.bed"
    with part.open("wb") as out:
        subprocess.run([str(runtime/"annotation-python/bin/bedops"),"--partition",str(genes)],stdout=out,check=True,env=env)
    overlap=work/"overlap.bed"
    with overlap.open("wb") as out, part.open("rb") as inp:
        subprocess.run([str(runtime/"annotation-python/bin/bedmap"),"--echo","--echo-map-id-uniq","--delim","\t","-",str(genes)],
                       stdin=inp,stdout=out,check=True,env=env)
    original_rule(runtime,"make_all_genes_snake",work,{},
                  {"out_dir":work,"specificity_matrix_file":args.specificity,"specificity_matrix_name":"dataset"}, {},env)
    keep=work/"annot-keep.tsv.gz"
    for control in (False,True):
        input_matrix=work/"all_genes.dataset.csv" if control else args.specificity
        params={"out_dir":work,"run_prefix":"dataset","chromosome":str(chrom),"annotations":labels,
                "all_genes":control,"keep_annots":not control}
        if control: params["annotations"]=["all_genes_in_dataset"]
        original_rule(runtime,"make_annot_from_geneset_all_chr_snake",work,
                      {"chrom_bfile":bim,"overlap_segments":overlap,"spec_matrix":input_matrix},
                      params, {"combined_annot_keep":keep}, env)
    return (work/("dataset.COMBINED_ANNOT.%d.annot.gz"%chrom),work/("all_genes_in_dataset.%d.annot.gz"%chrom),keep)


def emit_variants(keep, dest):
    with gzip.open(keep,"rt") as inf, gzip.open(dest,"wt") as outf:
        rows=csv.DictReader(inf,delimiter="\t")
        writer=csv.writer(outf,delimiter="\t",lineterminator="\n")
        fields=["CHR","SNP","CM","BP","GENES"]
        writer.writerow(fields)
        for row in rows:
            writer.writerow([row[c] for c in fields])


def save_block(args, chrom, labels, work, target, env):
    references=reference_hashes(args,chrom)
    annotation,control,_=annotations(args,chrom,labels,work,env)
    bfile=args.reference/("data/ldsc/1000G_EUR_Phase3_plink/1000G.EUR.QC.%d"%chrom)
    for suffix in (".bed",".bim",".fam"):
        need(Path(str(bfile)+suffix))
    print_snps=need(args.reference/"data/ldsc/print_snps.txt")
    for annot in (annotation,control):
        prefix=Path(str(annot)[:-len(".annot.gz")])
        call([args.runtime/"ldsc-python/bin/python",args.runtime/"ldsc/ldsc.py","--l2","--bfile",bfile,
              "--ld-wind-cm","1","--annot",annot,"--thin-annot","--out",prefix,"--print-snps",print_snps],
             work,prefix.name+".ldsc",env)
        for tail in TAILS:
            product(Path(str(prefix)+tail))
    (work/"per_annotation").mkdir()
    original_rule(args.runtime,"split_ldscores_snake",work,
                  {"ldscore":work/("dataset.COMBINED_ANNOT.%d.l2.ldscore.gz"%chrom)},
                  {"out_dir":work,"run_prefix":"dataset","chromosome":str(chrom)}, {},env)
    scores=target/"scores"
    scores.mkdir(parents=True)
    for prefix in ["all_genes_in_dataset"]+["dataset__"+x for x in labels]:
        directory=work if prefix=="all_genes_in_dataset" else work/"per_annotation"
        for tail in TAILS:
            name=prefix+"."+str(chrom)+tail
            shutil.copyfile(product(directory/name),scores/name)
    return {"chromosome":chrom,"annotations":labels,"window_kb":args.window_kb,
            "reference_sha256":references,"cellect_commit":COMMIT,"ldsc_commit":LDSC,
            "specificity_sha256":sha(args.specificity),
            "outputs_sha256":{"scores/"+f.name:sha(f) for f in sorted(scores.iterdir())}}


def validate_block(args,directory,chrom):
    path=directory/("chr%d"%chrom)
    if (path/"results").is_dir(): path=path/"results"
    rec=json.loads(need(path/"run.json").read_text())
    if rec.get("operation")!="ld-scores" or rec.get("version")!=VERSION or rec.get("status") not in ("completed","completed-with-warnings") or rec.get("chromosome")!=chrom:
        raise ValueError("Expected a completed CELLECT 1.3.0 score block for chromosome "+str(chrom))
    validate_labels(rec["annotations"])
    if (rec.get("cellect_commit"),rec.get("ldsc_commit")) != (COMMIT,LDSC) or rec.get("reference_sha256") != reference_hashes(args,chrom):
        raise ValueError("Source revision or reference inputs differ from the score block for chromosome " + str(chrom) + ". Restore the correct reference or recompute the block.")
    names=["all_genes_in_dataset"]+["dataset__"+x for x in rec["annotations"]]
    files={name+"."+str(chrom)+tail for name in names for tail in TAILS}
    if set(rec["outputs_sha256"])!={"scores/"+s for s in files}:
        raise ValueError("Incomplete cell-type or control score block for chromosome "+str(chrom))
    for name in files:
        if sha(need(path/"scores"/name)) != rec["outputs_sha256"]["scores/"+name]:
            raise ValueError("Changed reusable LD score file: "+name)
    return path,rec,files


def regress(args,blocks,work,target,env):
    linked=work/"linked"
    linked.mkdir()
    labels,first,window=None,None,None
    block_hashes={}
    inherited=[]
    for chrom in range(1,23):
        source,rec,files=validate_block(args,blocks,chrom)
        inherited.extend(rec.get("warnings",[]))
        block_hashes[str(chrom)]=sha(source/"run.json")
        if labels is None: labels,first,window=rec["annotations"],rec["specificity_sha256"],rec["window_kb"]
        if (rec["annotations"],rec["specificity_sha256"],rec["window_kb"])!=(labels,first,window):
            raise ValueError("Chromosome blocks must have identical specificity inputs, window size and ordered cell types.")
        for filename in files:
            p=source/"scores"/filename
            (linked/p.name).symlink_to(p.resolve())
    # The original parser uses whitespace separation. Relative links keep temporary directory names out of the CTS prefixes.
    cts=work/"dataset.ldcts"
    cts.write_text("".join("dataset__"+x+"\tlinked/dataset__"+x+".\n" for x in labels))
    baseline=args.reference/"data/ldsc/baseline_v1.1_thin_annot/baseline."
    weights=args.reference/"data/ldsc/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
    reference_digests={}
    for chrom in range(1,23):
        for component, tails in ((weights,(".l2.ldscore.gz",)),(baseline,TAILS)):
            for tail in tails:
                item=need(Path(str(component)+str(chrom)+tail))
                reference_digests[str(item.relative_to(args.reference))]=sha(item)
    out=work/"regression"
    call([args.runtime/"ldsc-python/bin/python",args.runtime/"ldsc/ldsc.py","--h2-cts",need(args.sumstats),
          "--ref-ld-chr",str(baseline)+","+str(linked/"all_genes_in_dataset."),
          "--w-ld-chr",weights,"--ref-ld-chr-cts",cts,"--out",out],work,"original-h2-cts",env)
    raw=product(work/"regression.cell_type_results.txt")
    shutil.copyfile(raw,target/"original.cell_type_results.txt")
    shutil.copyfile(product(work/"regression.log"),target/"original.ldsc.log")
    failed=[]
    with raw.open() as f,(target/"prioritization.tsv").open("w") as out:
        rows=csv.DictReader(f,delimiter="\t")
        out.write("annotation\tbeta\tbeta_se\tpvalue\n")
        seen=set()
        for row in rows:
            name=row["Name"]
            if not name.startswith("dataset__") or name[9:] not in labels or name in seen:
                raise ValueError("Unexpected original prioritization label: "+name)
            seen.add(name)
            values=[row[k] for k in ("Coefficient","Coefficient_std_error","Coefficient_P_value")]
            try:
                beta,se,p=map(float,values)
                reportable=math.isfinite(beta) and math.isfinite(se) and se>0 and math.isfinite(p) and 0<=p<=1
            except ValueError:
                reportable=False
            if not reportable: failed.append(name[9:])
            out.write("\t".join([name[9:]]+values)+"\n")
        if len(seen)!=len(labels): raise ValueError("Missing original prioritization results.")
    warnings=list(dict.fromkeys(inherited))
    if failed:
        warnings.append("UNREPORTABLE cell-type results: " + ", ".join(failed) + ". Original fields are retained. Check allele alignment, GWAS coverage, annotation variation and LD collinearity before interpreting or retrying.")
    return {"annotations":labels,"specificity_sha256":first,"window_kb":window,"autosomes":22,
            "gwas_sha256":sha(args.sumstats),"ld_block_sha256":block_hashes,"regression_references_sha256":reference_digests,
            "unreportable_annotations":failed,"reported_annotations":len(labels)-len(failed),
            "warnings":warnings,"status":"unreportable" if len(labels)==len(failed) else "completed-with-warnings" if warnings else "completed"}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["annotate","ld-scores","prioritize"])
    for name in ["runtime","reference","specificity","bim","gene-coordinates","chrom-sizes","ld-scores","sumstats","out"]:
        parser.add_argument("--"+name,type=Path, required=name in ("out","runtime"))
    parser.add_argument("--chrom",type=int,choices=range(1,23))
    parser.add_argument("--window-kb",type=int,default=100)
    parser.add_argument("--threads",type=int,default=1)
    args=parser.parse_args()
    for key,arg in vars(args).copy().items():
        if isinstance(arg,Path):setattr(args,key,arg.expanduser().resolve())
    if args.window_kb<0 or args.threads<1 or args.threads>22:raise ValueError("Use a nonnegative window and 1–22 chromosome workers.")
    if args.operation!="prioritize" and args.chrom is None:raise ValueError("Select an autosome with --chrom 1..22.")
    if args.operation=="prioritize" and (args.specificity is None)==(args.ld_scores is None):raise ValueError("Choose exactly one of --specificity and --ld-scores.")
    if args.operation!="annotate" and args.reference is None:raise ValueError("Supply the original --reference directory.")
    env=runtime_environment(args.runtime)
    labels,warnings=specificity(need(args.specificity)) if args.specificity else (None,[])
    final=args.out
    if final.exists(): raise ValueError("Choose a new output directory.")
    with tempfile.TemporaryDirectory(prefix=".cellect-",dir=args.out.parent) as tmp:
        work=Path(tmp)
        args.out=work/"products";args.out.mkdir()
        meta={}
        if args.operation=="annotate":
            annotation,control,kept=annotations(args,args.chrom,labels,work,env)
            shutil.copyfile(annotation,args.out/"annotation.tsv.gz");shutil.copyfile(control,args.out/"control.tsv.gz")
            emit_variants(kept,args.out/"variants.tsv.gz")
            meta.update(chromosome=args.chrom,annotations=labels,window_kb=args.window_kb)
        elif args.operation=="ld-scores":
            meta.update(save_block(args,args.chrom,labels,work,args.out,env))
        else:
            blocks=args.ld_scores
            if blocks is None:
                blocks=work/"blocks";blocks.mkdir()
                def make(chrom):
                    ws=work/("work-"+str(chrom));ws.mkdir()
                    out=blocks/("chr"+str(chrom))
                    data=save_block(args,chrom,labels,ws,out,env)
                    write_json(out/"run.json",dict(data,operation="ld-scores",status="completed",version=VERSION,warnings=[]))
                with concurrent.futures.ThreadPoolExecutor(args.threads) as pool:
                    list(pool.map(make,range(1,23)))
            meta.update(regress(args,blocks,work,args.out,env))
        if "outputs_sha256" not in meta:
            meta["outputs_sha256"]={str(p.relative_to(args.out)):sha(p) for p in sorted(args.out.rglob("*")) if p.is_file()}
        all_warnings=list(dict.fromkeys(warnings+meta.get("warnings",[])))
        meta.update(operation=args.operation,version=VERSION,warnings=all_warnings)
        if meta.get("status")!="unreportable":
            meta["status"]="completed-with-warnings" if all_warnings else "completed"
        write_json(args.out/"run.json",meta)
        args.out.rename(final)


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="_original-rule":
        context=json.loads(Path(sys.argv[3]).read_text())
        runpy.run_path(sys.argv[2],init_globals={"snakemake":SimpleNamespace(**context),"sys":sys})
    else:
        try:main()
        except Unavailable as error:
            print("SKIP3. "+str(error),file=sys.stderr);sys.exit(3)
        except Exception as error:
            print("FAIL2. "+str(error)+". Check source inputs and retry in a new directory.",file=sys.stderr);sys.exit(2)
