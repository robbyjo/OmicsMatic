"""Run the paper's ancIBD v0.5 comparator on all fifteen real Hazelton pairs privately."""
import argparse
import contextlib
import hashlib
import itertools
from pathlib import Path
import subprocess

from ancIBD.IO.prepare_h5 import vcf_to_1240K_hdf
from ancIBD.run import hapBLOCK_chroms

def run(root):
    source=root/"example_hazelton_chr3.vcf.gz"
    if not (root/(source.name+".csi")).exists():
        subprocess.run(["bcftools","index",str(source)],check=True)
    prefix=str(root/"source-hazelton.ch")
    hdf=Path(prefix+"3.h5")
    if not hdf.exists():
        vcf_to_1240K_hdf(in_vcf_path=str(source),path_vcf=str(root/"source-hazelton.ch3.vcf"),
                          path_h5=str(hdf),marker_path=str(root/"snps_bcftools_ch3.csv"),
                          map_path=str(root/"v51.1_1240k.snp"),af_path=str(root/"v51.1_1240k_AF_ch3.tsv"),
                          col_sample_af="",buffer_size=20000,chunk_width=8,chunk_length=20000,ch=3)
    ids=[x.split()[1] for x in (root/"hazelton-gt.fam").open()]
    pairs=list(itertools.combinations(ids,2))
    assert len(pairs)==15
    res=hapBLOCK_chroms(folder_in=prefix,iids=ids,run_iids=pairs,ch=3,l_model="h5",e_model="haploid_gl",
                        h_model="FiveStateScaled",t_model="standard",p_model="hapROH",p_col="variants/AF_ALL",
                        ibd_in=1,ibd_out=10,ibd_jump=400,min_cm=6,cutoff_post=0.99,max_gap=0.0075,processes=1)
    res.to_csv(root/"ancibd-measured.tsv",sep="\t",index=False)
    assert set(res[["iid1","iid2"]].to_numpy().flatten())<=set(ids)
    norm=res[["iid1","iid2","ch","StartM","EndM"]].copy()
    norm.columns=["iid1","iid2","chrom","start_cm","end_cm"]
    norm["start_cm"]*=100
    norm["end_cm"]*=100
    norm.to_csv(root/"ancibd-measured.cm.tsv",sep="\t",index=False)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    a=p.parse_args()
    with (a.root/"ancibd-measured.log").open("x") as f,contextlib.redirect_stdout(f):
        run(a.root.resolve())
