"""Compare diploid genotype and allele-count emissions on a measured Ranis chromosome."""
import argparse
import contextlib
import json
import subprocess
from pathlib import Path
from hapsburg.PackagesSupport.hapsburg_run import hapsb_chrom
from native_compare import comparison, digest


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("jar","study-root","out"):
        p.add_argument("--"+opt,required=True,type=Path)
    a=p.parse_args()
    a.out.mkdir(exist_ok=False,parents=True)
    ref=a.study_root/"refs/all1240"
    prefix=a.study_root/"targets/P025/chr22"
    report={"jar_sha256":digest(a.jar),"paper":"P025","chromosome":22,"reference_samples":64,"results":{}}
    for native,source_model in (("diploid","diploid_gt"),("readcounts","readcount")):
        source=a.out/(native+"-original")
        dest=a.out/(native+"-native")
        with (a.out/(native+"-source.log")).open("x") as stream, contextlib.redirect_stdout(stream):
            hapsb_chrom(iid="RNI013",ch=22,path_targets=str(prefix),h5_path1000g=str(ref/"chr"),
                        meta_path_ref=str(ref/"meta_df_all.csv"),folder_out=str(source)+"/",
                        p_model="Eigenstrat",e_model=source_model,n_ref=64,readcounts=native=="readcounts",
                        random_allele=False,logfile=False,e_rate=.01,e_rate_ref=.003,roh_min_l_final=.04)
        cmd=["java","-Xmx4g","-jar",str(a.jar),"haproh","infer","--iid","RNI013","--chrom","22",
             "--target",str(prefix),"--reference",str(ref/"chr22.hdf5"),"--meta",str(ref/"meta_df_all.csv"),
             "--n-ref","64","--random-allele","false","--reference-error","0.003","--mode",native,"--out",str(dest)]
        with (a.out/(native+"-native.log")).open("x") as stream:
            subprocess.run(cmd,check=True,stdout=stream,stderr=subprocess.STDOUT)
        report["results"][native]=comparison(dest,source/"RNI013/chr22")
    (a.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__=="__main__":
    main()
