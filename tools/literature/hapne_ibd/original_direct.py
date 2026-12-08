"""Run the untouched PyPI estimator and histogram script directly as independent command controls."""
import argparse,configparser,logging,os,random
from pathlib import Path
def main():
    a=argparse.ArgumentParser();a.add_argument("operation",choices=["fit","hist"]);a.add_argument("inputs",type=Path);a.add_argument("out",type=Path);a.add_argument("--sample-size",type=int,default=256);a.add_argument("--build",default="grch37");a.add_argument("--mode",default="fixed");a.add_argument("--bootstraps",type=int,default=10);a.add_argument("--seed",type=int,default=25180);a.add_argument("--yearly-rate-growth",type=float,default=.001);a.add_argument("--cm-column",type=int,default=10);a.add_argument("--u-min",type=float);a.add_argument("--u-max",type=float);a.add_argument("--t-max",type=int);a.add_argument("--sigma2",type=float);a.add_argument("--filter-regions",choices=["True","False"]);a.add_argument("--nb-parameters",type=int);args=a.parse_args()
    p=args.out.resolve();p.mkdir(parents=True,exist_ok=False);inp=args.inputs.resolve()
    os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",MPLBACKEND="Agg",NUMBA_NUM_THREADS="1")
    import numpy as np
    from hapne import hapne_ibd
    from hapne.ibd import build_hist
    random.seed(args.seed);np.random.seed(args.seed);logging.basicConfig(level=logging.INFO)
    cfg=configparser.ConfigParser();cfg["CONFIG"]={"output_folder":str(p),"population_name":"HapNe_qualification","genome_build":args.build}
    c=cfg["CONFIG"]
    if args.operation=="hist":
        c["ibd_files"]=str(inp);c["column_cm_length"]=str(args.cm_column);build_hist(cfg)
    else:
        c["hist_files"]=str(inp);c["nb_samples"]=str(args.sample_size);c["mode"]=args.mode;c["nb_bootstraps"]=str(args.bootstraps);c["yearly_rate_growth"]=str(args.yearly_rate_growth);c["save_bootstraps"]="True"
        for k in ("u_min","u_max","t_max","sigma2","filter_regions","nb_parameters"):
            val=getattr(args,k)
            if val is not None:c[k]=str(val)
        hapne_ibd(cfg)
if __name__=="__main__":main()
