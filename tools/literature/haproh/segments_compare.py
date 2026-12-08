"""Validate hapROH 0.70 postprocessing against the authors' measured southern Levant data and original Python."""
import argparse
import contextlib
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from hapsburg.postprocessing import PostProcessing
from hapsburg.PackagesSupport.fit_ne import MLE_ROH_Ne
from hapsburg.PackagesSupport.pp_individual_roh_csvs import combine_ROH_df

DIRECT = {"standard": ("seeded", "I1178", "20"), "low-memory": ("seeded-lowmem", "I1178", "20"),
          "full-reference": ("vignette", "I1178", "20"), "no-reported-tract": ("unseeded", "I0644", "22")}
PROFILES = {"default": (.999, .02, .04, .005, .02, .04, 0),
            "permissive": (.95, .002, .007, 0, .002, .007, 0),
            "extend": (.99, .005, .01, .02, .005, .01, 17)}
COHORT = {"source-wrapper": (50, .5), "source-core": (100, .5), "high-density": (250, .5),
          "unmerged": (0, 0)}
CUTS = [4, 8, 12, 20]
ESTIMATES = [8, 12, 16, 20]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def write_roster(path, cohort):
    with path.open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["iid", "pop", "path"])
        for row in cohort.itertuples():
            writer.writerow([row.iid, row.pop, "reference/" + row.iid + "_roh_full.csv"])


def oracle(stage, direct):
    out = stage/"oracle"
    out.mkdir(exist_ok=True)
    evidence = {"chromosomes": {}, "cohorts": {}, "population_ranges": {}}
    for label, (mode, iid, chrom) in DIRECT.items():
        folder = direct/mode/iid/("chr" + chrom)
        post = np.loadtxt(folder/"posterior0.csv", delimiter=",")
        facts = {p: sha(folder/p) for p in ["posterior0.csv", "map.csv", "pos.csv", "roh.csv"]}
        record = {"n_markers": len(post), "source_files_sha256": facts, "profiles": {}}
        for name, (cut, initial, final, gap, short, long, ext) in PROFILES.items():
            pp = PostProcessing(str(folder) + "/", output=False, save=False)
            pp.set_params(cutoff_post=cut, roh_min_l_initial=initial, roh_min_l_final=final,
                          max_gap=gap, min_len1=short, min_len2=long, snps_extend=ext)
            with contextlib.redirect_stdout(io.StringIO()):
                result = pp.call_roh(iid=iid, ch=int(chrom))
            p = out/f"{label}_{name}.csv"
            result.to_csv(p, index=False)
            if name == "default":
                match(pd.read_csv(folder/"roh.csv"), pd.read_csv(p), ["iid","ch"])
            record["profiles"][name] = {"calls": len(result), "sum_cm": float(result.lengthM.sum()*100),
                                       "source_output_sha256": sha(p)}
        evidence["chromosomes"][label] = record

    published = pd.read_csv(stage/"reference/combined_roh05.csv", sep="\t")
    write_roster(stage/"all.tsv", published)
    admitted = published[published["sum_roh>20"] < 50]
    write_roster(stage/"vignette.tsv", admitted)
    df = {iid: pd.read_csv(stage/"reference"/(iid+"_roh_full.csv")) for iid in published.iid}
    for label, (density, gap) in COHORT.items():
        results = combine_ROH_df([df[i].copy() for i in published.iid], iids=published.iid.values,
                                 pops=published["pop"].values, min_cm=CUTS, snp_cm=density,
                                 gap=gap, output=False, sort=True)
        path = out/(label+".csv")
        results.to_csv(path, index=False)
        evidence["cohorts"][label] = {"individuals": len(results), "raw_segments": sum(map(len,df.values())),
               "retained_segments": int(results["n_roh>4"].sum()), "zero_after_filter": int((results["n_roh>4"]==0).sum()),
               "sum_cM_over_4": float(results["sum_roh>4"].sum()), "source_output_sha256": sha(path)}
        if label == "source-wrapper":
            evidence["deposited_summary_max_abs_difference"] = match(
                published[results.columns].sort_values("iid").reset_index(drop=True),
                results.sort_values("iid").reset_index(drop=True), ["iid","pop"])
    from hapsburg.figures.plot_bars import create_cousins_roh, create_Ne_roh
    curves = np.vstack((create_cousins_roh(), create_Ne_roh()))*100
    scenarios = [f"Expected cousin degree {d}" for d in range(1,4)]+[f"Expected 2Ne={n}" for n in (400,800,1600,3200,6400)]
    with (out/"expectations.tsv").open("w") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["scenario","lower_cM","upper_cM","expected_sum_cM"])
        for label, row in zip(scenarios,curves):
            for lo,hi,value in zip(CUTS,[8,12,20,300],row):writer.writerow([label,lo,hi,value])
    for high in ESTIMATES:
        lengths = np.empty(len(admitted), dtype=object)
        for n, iid in enumerate(admitted.iid): lengths[n] = df[iid].lengthM.values*100
        model = MLE_ROH_Ne(endog=lengths, min_len=4, max_len=high, error_model=False, output=False)
        ns = np.logspace(2,5,1000)
        fitted = model.fit_ll_profile(ns=ns).iloc[0]
        scores = [model.loglike(params=[n]) for n in ns]
        tab = pd.DataFrame({"size_2Ne": ns, "diploid_Ne": ns/2, "log_likelihood": scores})
        path = out/f"fit{high}.tsv"
        tab.to_csv(path, sep="\t", index=False)
        evidence["population_ranges"][str(high)] = {"n_individuals": len(admitted), "grid_points": len(ns),
            "point": fitted["coef"]/2, "lower": fitted["0.025"]/2, "upper": fitted["0.975"]/2,
            "maximum_loglikelihood": float(max(scores)), "source_profile_sha256": sha(path)}
    expected = [5284.379856,2855.793239,11543.389971]
    result = evidence["population_ranges"]["20"]
    assert np.allclose([result[x] for x in ["point","lower","upper"]], expected, atol=6e-7, rtol=0)
    dump(stage/"oracle-summary.json", evidence)
    return evidence


def match(reference, result, strings):
    assert list(reference.columns) == list(result.columns), (list(reference.columns), list(result.columns))
    assert len(reference) == len(result)
    maximum = 0.0
    for k in reference:
        if k in strings: assert reference[k].astype(str).tolist() == result[k].astype(str).tolist(), k
        elif len(reference):
            x,y=reference[k].to_numpy(dtype=float),result[k].to_numpy(dtype=float)
            np.testing.assert_allclose(x,y,rtol=2e-13,atol=1e-10,err_msg=k)
            maximum=max(maximum,float(np.max(np.abs(x-y))))
    return maximum

def native(stage, direct, jar, java):
    evidence = json.loads((stage/"oracle-summary.json").read_bytes())
    out = stage/("native-"+sha(jar)[:12])
    out.mkdir()
    def run(op, label, args):
        target = out/label
        command = [str(java), "-jar", str(jar), "haproh", op, *map(str,args), "--out", str(target)]
        p = subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (out/(label+".log")).write_bytes(p.stdout)
        if p.returncode: raise ValueError((label,p.returncode,p.stdout.decode()[-1300:]))
        return target

    for label, (mode, iid, chrom) in DIRECT.items():
        folder = direct/mode/iid/("chr" + chrom)
        for name, (cut, initial, final, gap, short, long, ext) in PROFILES.items():
            target = run("segments",label+"-"+name,["--posterior",folder/"posterior0.csv","--map",folder/"map.csv",
                    "--positions",folder/"pos.csv","--iid",iid,"--chrom",chrom,"--cutoff-post",cut,
                    "--min-initial-cm",initial*100,"--min-final-cm",final*100,"--max-gap-cm",gap*100,
                    "--min-short-cm",short*100,"--min-long-cm",long*100,"--extend-snps",ext])
            scores = pd.read_csv(target/"roh.csv")
            source = pd.read_csv(stage/"oracle"/f"{label}_{name}.csv")
            rec = evidence["chromosomes"][label]["profiles"][name]
            rec["max_abs_difference"] = match(source,scores,["iid","ch"])
            rec["native_output_sha256"] = sha(target/"roh.csv")
    for label, (density, gap) in COHORT.items():
        options = ["--manifest",stage/"all.tsv","--min-snps-per-cm",density,"--max-gap-cm",gap]
        if label=="source-wrapper": options.extend(["--plot","true"])
        target = run("summarize",label,options)
        if label=="source-wrapper":
            expected = pd.read_csv(stage/"oracle/expectations.tsv",sep="\t")
            figure = pd.read_csv(target/"expected-length-bins.tsv",sep="\t")
            error = match(expected,figure,["scenario"])
            import fitz
            document = fitz.open(target/"roh-classes-001.pdf")
            assert len(document)==1
            page = document[0]
            pix = page.get_pixmap(matrix=fitz.Matrix(1.2,1.2),alpha=False)
            pix.save(out/"chart-review.png")
            pixels = np.frombuffer(pix.samples,dtype=np.uint8).reshape(-1,pix.n)
            colors = ["313695","abd9e9","fee090","d7191c"]
            painted = {c:int((np.abs(pixels[:,:3].astype(np.int16)-np.array(list(bytes.fromhex(c)))).max(axis=1)<=3).sum()) for c in colors}
            assert min(painted.values())>500,painted
            evidence["plotted_expectations"] = {"rows":len(figure),"scenarios":8,"source_integral_points_per_bin":10000,
                    "max_abs_difference_cM":error,"pdf_pages":len(document),"pixels_by_source_class_color":painted,
                    "pdf_sha256":sha(target/"roh-classes-001.pdf"),"render_sha256":sha(out/"chart-review.png")}
            document.close()
        reference = pd.read_csv(stage/"oracle"/(label+".csv")).sort_values("iid").reset_index(drop=True)
        test = pd.read_csv(target/"summary.csv").sort_values("iid").reset_index(drop=True)
        rec = evidence["cohorts"][label]
        rec["max_abs_difference"] = match(reference,test,["iid","pop"])
        bins = pd.read_csv(target/"length-bins.tsv",sep="\t")
        for row in bins.itertuples():
            ref = reference[reference.iid==row.iid].iloc[0]
            lo,hi = row.lower_exclusive_cM, row.upper_inclusive_cM
            for column, observed in [("sum_roh",row.sum_roh_cM),("n_roh",row.n_roh)]:
                expected = ref[f"{column}>{lo}"]-(0 if np.isnan(hi) else ref[f"{column}>{int(hi)}"])
                np.testing.assert_allclose(expected,observed,atol=1e-10,rtol=2e-13)
        groups = pd.read_csv(target/"population-summary.tsv",sep="\t")
        for _,row in groups.iterrows():
            members=reference[reference["pop"]==row["pop"]]
            assert len(members)==row["n_samples"]
            for k in CUTS:np.testing.assert_allclose(members[f"sum_roh>{k}"].mean(),row[f"mean_sum_roh>{k}"],atol=1e-10,rtol=2e-13)
        rec.update(native_output_sha256=sha(target/"summary.csv"),exclusive_bin_rows=len(bins),population_rows=len(groups))
    for high in ESTIMATES:
        target = run("population-size","fit"+str(high),["--manifest",stage/"vignette.tsv","--min-cm",4,"--max-cm",high])
        profile = pd.read_csv(target/"profile.tsv",sep="\t")
        reference = pd.read_csv(stage/"oracle"/f"fit{high}.tsv",sep="\t")
        match(reference,profile,[])
        result = pd.read_csv(target/"population-size.tsv",sep="\t").iloc[0]
        rec = evidence["population_ranges"][str(high)]
        assert result.individuals==rec["n_individuals"]
        for key,field in [("point","diploid_Ne"),("lower","diploid_lower"),("upper","diploid_upper")]:
            np.testing.assert_allclose(rec[key],result[field],atol=1e-10,rtol=2e-13)
        rec.update(max_abs_loglikelihood_difference=float(np.max(np.abs(reference.log_likelihood-profile.log_likelihood))),
                   source_and_native_grid_optima_and_limits_match=True,segments_in_range=int(result.segments_in_range),
                   native_profile_sha256=sha(target/"profile.tsv"))
    import importlib.metadata as metadata
    evidence.update(status="PASS",source_version=metadata.version("hapROH"),numpy=metadata.version("numpy"),
                    pandas=metadata.version("pandas"),statsmodels=metadata.version("statsmodels"),
                    runner_sha256=sha(jar),validator_sha256=sha(Path(__file__)),
                    cohort_source="https://github.com/hringbauer/hapROH/tree/0ceb29c021b942df0ea5f1d23b61e465953760b0/Notebooks/Vignettes",
                    published_cohort_sha256=sha(stage/"reference/combined_roh05.csv"))
    dump(out/"METHOD-COMPARISON.json",evidence)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["oracle","compare"])
    parser.add_argument("--stage", required=True, type=Path)
    parser.add_argument("--direct", required=True, type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--java", default="java")
    a = parser.parse_args()
    if a.operation == "oracle": oracle(a.stage.resolve(),a.direct.resolve())
    else: native(a.stage.resolve(),a.direct.resolve(),a.jar.resolve(),a.java)
