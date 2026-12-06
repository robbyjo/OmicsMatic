"""Run an independent, full chr21 HFFc6 control on public 4DN PLAC-seq mapped pairs."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess

from original_compare import compare


def prepare_inputs(pairs, sources, dest):
    dest.mkdir()
    long_dir,short_dir=dest/"contacts",dest/"contacts"
    long_dir.mkdir()
    counts=Counter()
    with gzip.open(pairs,"rt") as source, (long_dir/"HFF.chr1.long.intra.bedpe").open("x") as long, (short_dir/"HFF.chr1.shrt.vip.bed").open("x") as short:
        for line in source:
            row=line.split("\t")
            assert row[1]==row[3]=="chr21"
            a,b=sorted((int(row[2])-1,int(row[4])-1))
            if b-a < 1000:
                short.write(f"chr1\t{a}\t{b+1}\tcontact\n")
                counts["short"]+=1
            else:
                long.write(f"chr1\t{a}\t{a+1}\tchr1\t{b}\t{b+1}\n")
                counts["long"]+=1
    for source, out, size in [("P003-MboI10kb.txt","features.tsv",6),("P003-HFF-H3K4me3.bed.gz","anchors.tsv",3)]:
        opener = gzip.open if source.endswith(".gz") else open
        with opener(sources/source,"rt") as stream, (dest/out).open("x") as target:
            for line in stream:
                fields=line.rstrip().split("\t")
                if fields[0]=="chr21":
                    target.write("\t".join(["chr1", *fields[1:size]])+"\n")
                    counts[out]+=1
    return counts


def run(argv,log):
    with log.open("xb") as stream:
        proc=subprocess.run(list(map(str,argv)),stdout=stream,stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"Command exited {proc.returncode}. Inspect {log.name}.")
    return proc.returncode


def execute(a):
    w=a.out.absolute();w.mkdir()
    inputs=w/"inputs"
    tally=prepare_inputs(a.pairs, a.sources, inputs)
    raw=w/"direct";raw.mkdir()
    folds=dict(DATASET_NAME="HFF",OUT_DIR=str(raw)+"/", MACS2_PATH=str(inputs/"anchors.tsv"),
               GF_PATH=str(inputs/"features.tsv"),LONG_PATH=str(inputs/"contacts")+"/",SHORT_PATH=str(inputs/"contacts")+"/",
               LONG_FORMAT="[DATASET_NAME].[CHROMOSOME].long.intra.bedpe",SHORT_FORMAT="[DATASET_NAME].[CHROMOSOME].shrt.vip.bed",
               BIN_SIZE="10000",BINNING_RANGE="1000000",N_CHROMS="1",SEX_CHROMS="None")
    config=raw/"direct.maps";config.write_text("".join(k+"="+v+"\n" for k,v in folds.items()))
    common=["--dataset","HFF","--bin-size","10000","--range","1000000","--autosomes","1","--sex-chroms","none","--peaks",inputs/"anchors.tsv","--features",inputs/"features.tsv","--long-dir",inputs/"contacts","--short-dir",inputs/"contacts"]
    j=["java","-jar",a.jar,"maps"]
    codes={}
    def execute_set(commands):
        with ThreadPoolExecutor(max_workers=3) as pool:
            futures={name:pool.submit(run,cmd,w/(name+".log")) for name,cmd in commands.items()}
            codes.update({k:v.result() for k,v in futures.items()})
    execute_set({"direct-prepare":[a.python,a.original/"MAPS.py",config],
                 "native-prepare":j+["prepare",*common,"--out",w/"native"],"packaged-prepare":j+["prepare-original",*common,"--python",a.python,"--out",w/"adapter"]})
    sets=[f"reg_raw.chr1.HFF.10k.{s}" for s in ("and","xor")]
    prepare={n:{s:compare(raw/s,w/n/s) for s in sets} for n in ("native","adapter")}
    fit=w/"direct-fit";fit.mkdir()
    for s in sets: shutil.copyfile(raw/s,fit/s)
    tag="HFF.10k"
    execute_set({"direct-fit":[a.rscript,a.original/"MAPS_regression_and_peak_caller.r",str(fit)+"/",tag,10000,1,"None","pospoisson"],
                 "packaged-fit":j+["fit-call-original","--reg-dir",w/"native","--dataset",tag,"--bin-size",10000,"--autosomes",1,"--rscript",a.rscript,"--out",w/"fit"]})
    peaks=tag+".2.peaks"; bed=tag+".2.sig3Dinteractions.bedpe"
    execute_set({"direct-format":[a.rscript,a.original/"MAPS_peak_formatting.r",str(fit)+"/",tag,2,10000],
                 "native-call":j+["call-peaks","--fits",w/"fit/fits.tsv","--bin-size",10000,"--out",w/"call"]})
    execute_set({"native-format":j+["format-peaks","--peaks",w/"call/peaks.tsv","--bin-size",10000,"--out",w/"formatted"]})
    comparisons={}
    for n,p in [("packaged",w/"fit"/bed),("native_call",w/"call/sig3Dinteractions.bedpe"),("native_format",w/"formatted/sig3Dinteractions.bedpe")]:
        comparisons[n]=compare(fit/bed,p)
    fitted_tables={s:compare(fit/(s+".MAPS2_pospoisson"),w/"fit"/(s+".MAPS2_pospoisson")) for s in sets}
    peak_tables={label:compare(fit/peaks,path) for label,path in
                 [("source_adapter",w/"fit"/peaks),("native",w/"call/peaks.tsv")]}
    def keys(path, skip_header, chromosome):
        out=set()
        with path.open() as f:
            if skip_header:next(f)
            for row in f:
                fields=row.rstrip().split()
                if fields[0]==fields[3]==chromosome:
                    out.add(tuple(map(int,(fields[1],fields[2],fields[4],fields[5]))))
        return out
    original=keys(a.sources/"HFFc6_PLACSeq.Bing.loops.10kb.bedpe",False,"chr21")
    predicted=keys(fit/bed,True,"chr1")
    report=dict(status="PASS",jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),input_counts=tally,
                native_vs_original_preparation=prepare,complete_fitted_tables=fitted_tables,
                candidate_peak_tables=peak_tables,adjacent_1Mb_chr21_replay=comparisons,
                command_exits=codes,published_chr21_loop_coordinates=len(original),independent_chr21_loop_coordinates=len(predicted),
                exactly_shared_coordinates=len(original&predicted),only_in_publication=len(original-predicted),only_in_reanalysis=len(predicted-original),
                range=1000000,bin_size=10000,chromosome="chr21",staged_as="chr1",
                scope="One full chromosome, public 4DN five-prime contacts and independent ENCODE HFFc6 H3K4me3 anchors. One-base long ends and short contact spans approximate missing FEATHER alignment spans. Regression and post-fit multiplicity and clustering run in this chromosome-only context.")
    (w/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["pairs","sources","original","jar","python","rscript","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    execute(p.parse_args())
