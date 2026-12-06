"""Measure sensitivity of pyqtl TMM trimming to the NumPy log2 implementation, reporting aggregate counts only."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

def worker(gct,out):
    import numpy as np
    from numpy.core import _multiarray_umath as cpu
    from scipy.stats import rankdata
    import qtl.io
    import qtl.norm
    d=qtl.io.read_gct(str(gct),load_description=False)
    y=d.values.copy()
    if y.dtype!=np.float64:raise ValueError("Use float64 fractional input for this audit")
    y=y[np.any(y>0,axis=1)] if not np.all(np.any(y>0,axis=1)) else y
    n=y.sum(0)
    fractions=y/n
    quantiles=np.percentile(fractions,75,axis=0)
    ref=int(np.argmin(np.abs(quantiles-quantiles.mean())))
    with np.errstate(divide="ignore",invalid="ignore"):
        variance=(n-y)/n/y
        variance=(variance.T+variance[:,ref]).T
        logratio=np.log2(fractions.T/fractions[:,ref]).T
        abundance=.5*(np.log2(fractions).T+np.log2(fractions[:,ref])).T

    def calculate(l,a,w):
        ranks,levels=rankdata(l),rankdata(a)
        lo=np.floor(len(l)*.3)+1;la=np.floor(len(l)*.05)+1
        keep=(ranks>=lo)&(ranks<=len(l)+1-lo)&(levels>=la)&(levels<=len(l)+1-la)
        return 2**(np.nansum(l[keep]/w[keep])/np.nansum(1/w[keep])),keep
    def mantissa_log(x,mode):
        m,e=np.frexp(x)
        if mode=="upper":
            m=m*2;e-=1
        elif mode=="symmetric":
            ix=m<math.sqrt(.5)
            m=np.where(ix,2*m,m);e=e-ix
            return e+np.fromiter(map(math.log1p,m-1),float)/math.log(2)
        return e+np.fromiter(map(math.log,m),float)/math.log(2)
    funcs={
        "contiguous_numpy":np.log2,
        "system_math_log2":lambda x:np.fromiter(map(math.log2,x),float),
        "extended_log2_then_float64":lambda x:np.log2(x.astype(np.longdouble)).astype(float),
        "mantissa_lower":lambda x:mantissa_log(x,"lower"),
        "mantissa_upper":lambda x:mantissa_log(x,"upper"),
        "symmetric_log1p":lambda x:mantissa_log(x,"symmetric"),
    }
    results={k:dict(libraries_with_different_mask=0,trim_memberships_changed=0,max_relative_unscaled_factor_error=0.0) for k in funcs}
    masks=[];true=[]
    for i in range(y.shape[1]):
        fin=np.isfinite(logratio[:,i])&np.isfinite(abundance[:,i])&(abundance[:,i]>-1e10)
        x,r,w=fractions[fin,i],fractions[fin,ref],variance[fin,i]
        factor,keep=calculate(logratio[fin,i],abundance[fin,i],w)
        true.append(factor)
        masks.append(hashlib.sha256(np.packbits(keep).tobytes()).hexdigest())
        for label,fun in funcs.items():
            alternative,selected=calculate(fun(x/r),.5*(fun(x)+fun(r)),w)
            diff=int(np.count_nonzero(selected!=keep));row=results[label]
            row["libraries_with_different_mask"]+=int(diff>0)
            row["trim_memberships_changed"]+=diff
            row["max_relative_unscaled_factor_error"]=max(row["max_relative_unscaled_factor_error"],abs(float(alternative/factor-1)))
    true=np.array(true)
    true/=np.exp(np.log(true).mean())
    observed=qtl.norm.edger_calcnormfactors(d)
    err=float(np.max(np.abs(true-observed)))
    if err>2e-14:raise AssertionError("The mask oracle differs from original normalized factors")
    with out.open("x") as f:json.dump(dict(shape=list(d.shape),reference_column_zero_based=ref,numpy_version=np.__version__,avx512_skx=bool(cpu.__cpu_features__.get("AVX512_SKX")),oracle_vs_qtl_max_abs=err,alternatives=results,masks=masks),f)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",action="store_true",help=argparse.SUPPRESS)
    a=p.parse_args()
    if a.worker:
        worker(a.counts,a.out);return
    with tempfile.TemporaryDirectory() as scratch:
        def launch(mode):
            env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
            env.pop("NPY_DISABLE_CPU_FEATURES",None)
            if mode=="without_avx512":env["NPY_DISABLE_CPU_FEATURES"]="AVX512F,AVX512CD,AVX512_SKX"
            path=Path(scratch)/(mode+".json")
            subprocess.run([sys.executable,__file__,"--worker","--counts",str(a.counts),"--out",str(path)],env=env,check=True)
            return json.loads(path.read_bytes())
        modes=["default","without_avx512"]
        with ThreadPoolExecutor(max_workers=2) as ex:checks=dict(zip(modes,ex.map(launch,modes)))
    m0=checks["default"].pop("masks");m1=checks["without_avx512"].pop("masks")
    same_reference=checks["default"].pop("reference_column_zero_based")==checks["without_avx512"].pop("reference_column_zero_based")
    if len(m0)!=len(m1) or not same_reference:raise ValueError("Different source shape or reference library between CPU modes")
    out=dict(status="PASS",scope="Pandas float64 expected counts. Measured trim masks and factors relative to the actual installed NumPy and qtl 0.1.10.",libraries_with_different_original_mask_across_cpu_modes=sum(a!=b for a,b in zip(m0,m1)),operations=checks)
    with a.out.open("x") as f:json.dump(out,f,indent=2);f.write("\n")

if __name__=="__main__":main()
