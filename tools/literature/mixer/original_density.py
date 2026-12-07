"""Count weighted variants and density function calls for an original MiXeR test2 command."""
import argparse
import json
from pathlib import Path
import sys
import time


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runtime",required=True,type=Path)
    ap.add_argument("--original",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--time-stride",type=int,help="Time only the full density kernel using a sparse diagnostic tag subset.")
    a=ap.parse_args()
    sys.path.insert(0,str(a.runtime.resolve(strict=True)/"precimed"))
    import numpy as np
    from mixer.cli import initialize_mixer_plugin
    params=[json.loads((a.original/f"partial.fit2.rep{n}.json").read_bytes())["options"] for n in (1,2)]
    for field in ("bim_file","ld_file","trait1_file","trait2_file","seed","randprune_n","randprune_r2","chr2use","threads"):
        if params[0][field]!=params[1][field]:raise ValueError("The two test2 runs require separate tag calculations")
    # The test2 job uses the full panel and defaults, including one tag in 50 and 100 Monte Carlo draws.
    from mixer.cli import parse_args,fix_and_validate_args
    q=params[0]
    argv=["test2","--lib",q["lib"],"--chr2use","21","--bim-file",q["bim_file"],"--ld-file",q["ld_file"],
          "--trait1-file",q["trait1_file"],"--trait2-file",q["trait2_file"],"--load-params-file",
          str((a.original/"partial.fit2.rep1.json").resolve()),"--threads","1","--seed",str(q["seed"]),"--out",str(a.out)]
    args=parse_args(argv);fix_and_validate_args(args)
    lib=initialize_mixer_plugin(args)
    timing=None
    try:
        weights=lib.weights.copy()
        if a.time_stride:
            from mixer.cli import apply_bivariate_fit_sequence,calc_bivariate_pdf
            parameters=apply_bivariate_fit_sequence(args,lib)[0]
            subset=int(np.sum(weights[::a.time_stride]>0))
            if subset<1:raise ValueError("Timing stride selected no positive-weight tag")
            start=time.perf_counter()
            z,pdf=calc_bivariate_pdf(lib,parameters,a.time_stride)
            elapsed=time.perf_counter()-start
            if pdf.shape!=(1001,1001) or not np.isfinite(pdf).all():raise ValueError("Timing density was invalid")
            timing=dict(stride=a.time_stride,positive_weight_tags=subset,grid_points=int(pdf.size),
                        elapsed_seconds=elapsed,elapsed_per_retained_tag_seconds=elapsed/subset)
    finally:lib.dispose()
    stride=args.downsample_factor;kmax=args.kmax[0];active=int(np.sum(weights[::stride]>0))
    grid=np.arange(-25,25.00001,0.05)
    evaluated=len(grid)*int(np.sum(grid>=0))
    receipt=dict(status="PASS",test2_replicates_with_common_weight_inputs=2,tag_snps=len(weights),
                 positive_weight_tags=int(np.sum(weights>0)),positive_weight_tags_after_downsampling=active,
                 original_weight_sum=float(np.sum(weights)),stride=stride,monte_carlo_draws=kmax,
                 grid_axis_points=len(grid),grid_output_cells=len(grid)**2,distinct_grid_points_evaluated=evaluated,
                 density_function_calls_per_test2=active*kmax*evaluated,
                 implementation="https://github.com/precimed/mixer/blob/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b/src/bgmg_calculator_unified.cc")
    if timing:
        timing["linear_projection_seconds_for_default_kernel"]=timing["elapsed_per_retained_tag_seconds"]*active
        timing["interpretation"]="Hardware-specific short timing probe. The full benchmark uses the original stride 50."
        receipt["short_performance_probe"]=timing
    with a.out.open("x") as out:
        json.dump(receipt,out,indent=2)
        out.write("\n")


if __name__=="__main__":
    main()
