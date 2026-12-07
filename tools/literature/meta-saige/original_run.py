"""Run original chromosome 7 examples directly or through the packaged OmicsMatic CLI."""
import argparse
import os
from pathlib import Path
import subprocess

# Inputs and parameter grids from extdata/test_run*.R and extdata/test_scripts.
CASES = {
    "t2d-all": ("binary", None, 2, None, 10, ["lof", "missense_lof"], ["0.01", "0.001"]),
    "ldl-all": ("continuous", None, 3, None, 10,
                ["lof", "missense_lof", "missense_lof_synonymous"], ["0.01", "0.001", "0.0001"]),
    "t2d-gck": ("binary", "GCK", 2, None, 10, ["lof", "missense_lof"], ["0.01", "0.001"]),
    "ldl-npc1l1": ("continuous", "NPC1L1", 3, None, 10,
                   ["lof", "missense_lof", "missense_lof_synonymous"], ["0.01", "0.001", "0.0001"]),
    "t2d-gck-ancestry": ("binary", "GCK", 2, [1, 2], 10, ["missense_lof"], ["0.01"]),
    "t2d-gck-mac5": ("binary", "GCK", 2, None, 5, ["lof", "missense_lof"], ["0.01", "0.001"]),
    "t2d-gck-mac15": ("binary", "GCK", 2, None, 15, ["lof", "missense_lof"], ["0.01", "0.001"]),
}


def configure(inputs, case):
    trait, gene, count, ancestries, mac, groups, maf = CASES[case]
    gwas, markers, prefixes = [], [], []
    for i in range(1, count+1):
        cohort = inputs/f"cohort{i}"
        if trait == "binary":
            gwas.append(cohort/"GWAS_summary"/f"t2d_cohort{i}_step2_res_7.txt")
            base = cohort/"LD_mat"/f"cohort{i}_chr_7"
        else:
            gwas.append(cohort/"GWAS_summary"/f"WB_case1_group{i}_step2_LDL_chr7.txt")
            base = cohort/"LD_mat_cont"/f"WB_case1_group{i}_chr7"
        markers.append(str(base)+".marker_info.txt")
        prefixes.append(str(base)+"_")
    groupfile = inputs/"groupfiles/UKBexomeOQFE_chr7.gene.anno.hg38_PlinkMatch_v2.txt"
    return trait, gene, count, ancestries, mac, groups, maf, list(map(str, gwas)), markers, prefixes, str(groupfile)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", choices=CASES, required=True)
    p.add_argument("--inputs", type=Path, required=True, help="upstream extdata/test_input")
    p.add_argument("--runtime", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="new case directory")
    p.add_argument("--jar", type=Path, help="run OmicsMatic; default runs unmodified upstream CLI")
    p.add_argument("--r-library", type=Path, help="override the installed SKAT library for a comparison")
    p.add_argument("--timeout", type=int, default=7200)
    a = p.parse_args()
    out, runtime = a.out.absolute(), a.runtime.resolve(strict=True)
    trait, gene, count, ancestries, mac, groups, maf, gw, info, pref, gf = configure(
        a.inputs.resolve(strict=True), a.case)
    library = a.r_library.resolve(strict=True) if a.r_library else runtime/"r-library"
    out.mkdir()
    if a.jar is None:
        cmd = ["Rscript", "--vanilla", "inst/scripts/RV_meta_GC.R", "--num_cohorts", str(count),
               "--trait_type", trait, "--chr", "7", "--col_co", str(mac), "--info_file_path", *info,
               "--gene_file_prefix", *pref, "--gwas_path", *gw, "--output_prefix", str(out/"results.tsv"),
               "--groupfile", gf, "--annotation", *groups, "--mafcutoff", *maf,
               "--selected_genes", gene or "NULL", "--pval_cutoff", "0.01", "--GC_cutoff", "0.05"]
        if ancestries:
            cmd.extend(["--ancestry", *map(str, ancestries)])
    else:
        manifest = out/"cohorts.tsv"
        with manifest.open("x") as fd:
            fd.write("gwas\tmarker_info\tld_prefix"+("\tancestry" if ancestries else "")+"\n")
            for i in range(count):
                row = [gw[i], info[i], pref[i]]
                if ancestries:
                    row.append(str(ancestries[i]))
                fd.write("\t".join(row)+"\n")
        cmd = ["java", "-jar", str(a.jar.resolve(strict=True)), "meta-saige", "run",
               "--cohorts", str(manifest), "--chr", "7", "--trait", trait, "--groupfile", gf,
               "--annotations", ",".join(groups), "--maf", ",".join(maf), "--collapse-mac", str(mac),
               "--source", str(runtime/"R/MetaSAIGE.R"), "--r-library", str(library),
               "--timeout-seconds", str(a.timeout), "--out", str(out/"packaged")]
        if gene:
            cmd.extend(["--genes", gene])
    env = {**os.environ, "R_LIBS_USER": str(library),
           "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "R_DATATABLE_NUM_THREADS": "1"}
    with (out/"execution.log").open("xb") as log:
        result = subprocess.run(cmd, cwd=runtime, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=a.timeout+30)
    (out/"exit.txt").write_text(str(result.returncode)+"\n")
    raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
