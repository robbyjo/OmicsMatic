"""Run direct version-specific SnapATAC2 QC on the observed public P043 barcode partition."""
import argparse
import csv
import gzip
import json
import os
import shutil
from collections import Counter
from importlib.metadata import version
from pathlib import Path

for variable in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","RAYON_NUM_THREADS","POLARS_MAX_THREADS"):
    os.environ[variable]="1"


def original_fragments(bam,out):
    import snapatac2 as snap
    if version("snapatac2")!="2.4.0":
        raise ValueError("SnapATAC2 2.4.0 is required for this BAM conversion")
    out.mkdir()
    stats=snap.pp.make_fragment_file(bam_file=bam,output_file=out/"fragments.tsv.gz",is_paired=True,
                                      barcode_regex=r"^(\w+):.+",shift_left=4,shift_right=-5,min_mapq=30,
                                      chunk_size=50000000)
    (out/"alignment-statistics.txt").write_text(str(stats)+"\n")


def fragments_and_sizes(root):
    raw=root/"raw"
    originals=root/"originals"
    original=raw/"direct-fragments/fragments.tsv.gz"
    packaged=raw/"packaged-fragments/results/fragments.tsv.gz"
    with gzip.open(original,"rb") as a, gzip.open(packaged,"rb") as b:
        source_lines=a.readlines()
        packaged_lines=b.readlines()
    if sorted(source_lines)!=sorted(packaged_lines):
        raise ValueError("Direct and packaged fragments differ as multisets")
    n=len(source_lines)
    positional_matches=sum(x==y for x,y in zip(source_lines,packaged_lines))
    barcode_matches=sum(x.split(b"\t")[3]==y.split(b"\t")[3] for x,y in zip(source_lines,packaged_lines))
    plain=raw/"fragments.tsv"
    if plain.exists():
        raise FileExistsError("Use a new private working location for plain source fragments")
    multiplicity=0
    by_chrom=Counter()
    with plain.open("xb") as f:
        for line in source_lines:
            f.write(line)
            chrom,start,end,barcode,count=line.rstrip().split(b"\t")
            multiplicity+=int(count)
            by_chrom[chrom.decode()]+=1
    source_sizes=dict(line.split("\t") for line in (originals/"mm10.chrom.sizes.lite").read_text().splitlines())
    ann=(originals/"genome.fa.ann").read_text().splitlines()
    index_sizes={ann[i].split()[1]:ann[i+1].split()[1] for i in range(1,len(ann),2)}
    if any(index_sizes.get(k)!=v for k,v in source_sizes.items()) or set(index_sizes)-set(source_sizes)!={"chrM"}:
        raise ValueError("BWA index and the authors' chromosome sizes unexpectedly differ")
    sizes=dict(source_sizes)
    sizes["chrM"]=index_sizes["chrM"]
    (raw/"mm10.with-mito.sizes").write_text("".join(k+"\t"+v+"\n" for k,v in sizes.items()))
    return {"matching_fragment_records_with_multiplicity":n,"rows_identical_in_original_output_order":positional_matches,
            "barcode_position_matches":barcode_matches,"read_pair_multiplicity_sum":multiplicity,
            "mitochondrial_fragment_rows":by_chrom["chrM"],"author_axis_contigs":len(source_sizes),
            "alignment_axis_contigs":len(index_sizes)}


def qc(edition,raw,sizes,annotation,out):
    import snapatac2 as snap
    import numpy as np
    if version("snapatac2")!=edition:
        raise ValueError("Wrong source release")
    out.mkdir()
    chrom={name:int(n) for name,n in (line.split("\t") for line in sizes.read_text().splitlines())}
    path=out/"unfiltered.h5ad"
    if edition=="2.4.0":
        obj=snap.pp.import_data(raw/"fragments.tsv",file=path,gene_anno=annotation,chrom_size=chrom,min_num_fragments=0,
                                min_tsse=0,sorted_by_barcode=False,shift_left=0,shift_right=0,n_jobs=1,tempdir=out)
        frame=obj.obs[:].to_pandas()
        threshold=(1000,10)
    else:
        obj=snap.pp.import_data(str(raw/"fragments.tsv"),str(annotation),chrom,output=str(path),min_num_fragments=0,
                                min_tsse=0,sorted_by_barcode=False,backed=None,n_jobs=1)
        frame=obj.obs
        threshold=(1500,2)
    try:
        names=list(obj.obs_names)
        with (out/"qc.tsv").open("w") as f:
            write=csv.writer(f,delimiter="\t",lineterminator="\n")
            keys=["n_fragment","tsse","frac_dup","frac_mito"]
            write.writerow(["barcode"]+keys+["keep"])
            for i in sorted(range(len(names)),key=names.__getitem__):
                vals=[np.asarray(frame[k])[i] for k in keys]
                passed=vals[0]>=threshold[0] and vals[1]>=threshold[1]
                write.writerow([names[i],int(vals[0]),*[format(float(v),".17g") for v in vals[1:]],str(bool(passed)).lower()])
    finally:
        if hasattr(obj,"close"):
            obj.close()
        elif obj.file:
            obj.file.close()


def raw_doublets(qc_input,blacklist,out):
    import snapatac2 as snap
    out.mkdir()
    result=out/"doublets.h5ad"
    shutil.copyfile(qc_input,result)
    data=snap.read(result,backed="r+")
    try:
        snap.pp.add_tile_matrix(data,bin_size=500,exclude_chroms=["chrM","M","chrUn*"],n_jobs=1)
        snap.pp.select_features(data,n_features=99999999,filter_lower_quantile=.005,filter_upper_quantile=.005,
                                blacklist=blacklist,max_iter=1,n_jobs=1)
        snap.pp.scrublet(data,features="selected",expected_doublet_rate=.08,random_state=0,n_jobs=1)
    finally:
        data.close()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    ops=parser.add_subparsers(dest="op",required=True)
    f=ops.add_parser("fragments");f.add_argument("bam",type=Path);f.add_argument("out",type=Path)
    p=ops.add_parser("prepare");p.add_argument("root",type=Path)
    p=ops.add_parser("qc")
    p.add_argument("edition",choices=["2.4.0","1.99.99.3"])
    for k in ("raw","sizes","annotation","out"):
        p.add_argument(k,type=Path)
    d=ops.add_parser("doublets")
    for k in ("qc_input","blacklist","out"):
        d.add_argument(k,type=Path)
    a=parser.parse_args()
    if a.op=="prepare":
        v=fragments_and_sizes(a.root);(a.root/"raw/fragment-check.json").write_text(json.dumps(v,indent=2)+"\n")
    elif a.op=="doublets":
        raw_doublets(a.qc_input,a.blacklist,a.out)
    elif a.op=="fragments":
        original_fragments(a.bam,a.out)
    else:
        qc(a.edition,a.raw,a.sizes,a.annotation,a.out)
