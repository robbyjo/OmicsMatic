"""Compare all source and packaged P180 quantiles and bootstraps, published graphics and measured study inputs."""
import argparse,csv,gzip,hashlib,json,math,re,statistics
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np

SIZES={"Central":13,"Eastern":7,"Sasun":5,"Western":11}


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def compare(root):
    coat=json.loads((root/"STUDY-FIGURES.json").read_bytes())
    with (root/"STUDY-FIGURE-S15.tsv").open() as f:
        pub={(r["group"],int(r["generation"])):r for r in csv.DictReader(f,delimiter="\t")}
    sizes=Counter()
    for c in range(1,23):
        s=json.loads((root/f"phase{c}/verified-dose.json").read_bytes())
        sizes["sites"]+=s["sites"];sizes["genotype_calls"]+=s["genotype_calls"]
    assert sizes=={"sites":838427,"genotype_calls":30183372}
    ans={};figrows=[]
    for g,n in SIZES.items():
        base=root/"cohorts"/g;perarm=[json.loads(q.read_bytes()) for q in (base/"audit").glob("*.json")]
        h=Counter();lens=[];pairs=defaultdict(list);person=defaultdict(list)
        for path in (base/"retained").glob("*.ibd.gz"):
            with gzip.open(path,"rt") as f:
                for line in f:
                    a,_,b,_,c,l,r,value=line.split();v=float(value)
                    assert v>=3
                    lens.append(v);pairs[tuple(sorted((a,b)))].append(v);person[a].append(v);person[b].append(v)
                    h["at_least_10"]+=v>=10;h["outside_histogram"]+=v>=20.5
        assert len(perarm)==39 and sum(r["retained"] for r in perarm)==len(lens) and sum(r["outside_histogram"] for r in perarm)==h["outside_histogram"]
        byarm={r["arm"]:r["retained"] for r in perarm}
        mass=sum(lens)
        res=dict(samples=n,phase_sites_per_arm_total=sum(r["segregating_variants"] for r in perarm),raw_calls=sum(r["raw"] for r in perarm),
                 at_least_3=len(lens),exactly_3=sum(r["exactly_3_cM"] for r in perarm),at_least_10=h["at_least_10"],outside_histogram=h["outside_histogram"],
                 total_pair_count=math.comb(n,2),pairs_with_retained_segments=len(pairs),people_with_retained_segments=len(person),
                 largest_pair_share_of_total_cm=max(map(sum,pairs.values()))/mass,arms_without_segments=sum(v==0 for v in byarm.values()),
                 retained_segment_median_cm=statistics.median(lens),maximum_cm=max(lens),pair_mean_median_cm=statistics.median(map(statistics.mean,pairs.values())),
                 person_mean_median_cm=statistics.median(map(statistics.mean,person.values())),published_S14_median=coat["S14"]["boxes"][g]["median_cm"],profiles={})
        for horizon,expected in [(125,100),(100,75)]:
            direct=root/("direct-125" if horizon==125 else "primary")/g/"HapNe"
            package=root/("packaged-125" if horizon==125 else "pack")/g/"original/HapNe"
            for fn in ["hapne.csv","hapne.boot"]:assert sha(direct/fn)==sha(package/fn),(g,horizon,fn)
            boots=np.loadtxt(direct/"hapne.boot");assert boots.shape==(100,horizon-1) and np.all(np.isfinite(boots)) and np.all(boots>0)
            with (direct/"hapne.csv").open() as f:
                rows=list(csv.DictReader(f))
            assert len(rows)==expected and list(rows[0])==["TIME","Q0.025","Q0.25","Q0.5","Q0.75","Q0.975"]
            within=0;overlap=0;deltas=[]
            for i,row in enumerate(rows,1):
                assert int(row["TIME"])==i
                l,q1,med,q3,u=[int(row[k]) for k in ("Q0.025","Q0.25","Q0.5","Q0.75","Q0.975")]
                assert 0<l<=q1<=med<=q3<=u
                p=pub[g,i];pl,pc,pu=[float(p[k]) for k in ["lower_95_approx","center_approx","upper_95_approx"]]
                within+=pl<=med<=pu;overlap+=max(l,pl)<=min(u,pu);deltas.append(med-pc)
                if horizon==125:figrows.append(dict(group=g,generation=i,source_q025=l,source_q25=q1,source_q50=med,source_q75=q3,source_q975=u,
                    published_center_approx=pc,published_lower_95_approx=pl,published_upper_95_approx=pu))
            log=(root/("direct-125" if horizon==125 else "primary")/(g+".log")).read_text(errors="replace")
            cutoff=re.search(r"Last bin considered after filtering out small counts:\s+([0-9.]+)",log)
            warnings=sorted(set(re.findall(r"RuntimeWarning: ([^\n]+)",log)))
            assert cutoff
            res["profiles"][str(horizon)]=dict(output_generations=expected,curve_quantile_values=5*expected,
                source_and_package_csv_and_bootstraps_byte_identical=True,compared_bootstrap_values=int(boots.size),
                sparse_bin_upper_limit_M=float(cutoff[1]),source_numerical_warnings=warnings,
                source_q50_at_selected_generations={i:int(rows[i-1]["Q0.5"]) for i in (1,25,50,75,100) if i<=expected},
                source_q50_within_published_shaded_band=within,source_and_published_shaded_bands_overlap=overlap,
                median_center_absolute_difference=float(np.median(np.abs(deltas))))
        ans[g]=res
    with (root/"STUDY-COMPARISON.tsv").open("w") as f:
        w=csv.DictWriter(f,figrows[0],delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(figrows)
    result=dict(status="PASS_WITH_DIFFERENCES_FROM_PUBLISHED_CURVES",source_subpanel="36 WGS participants only, GRCh37, 22 autosomes, 39 HapNe arms. The separate Illumina array omits Sasun. The authors' precise S14/S15 sample roster, IBD calls, histograms, maps, estimator release/configuration and random seed were unreported.",
       original_release="HapNe 1.20240807",genotype_calls_verified=dict(sizes),samples=36,groups=ans,
       calculation="SHAPEIT5 5.1.1 reference-assisted phasing, hap-IBD >=3 cM after calling, regularised HapNe, seed 25180, 100 bootstrap replicates. t_max=125 is the release default yielding 100 plotted generations; t_max=100 yields 75 published-format rows in this software.",
       result_scope="The sample-size and plotted-value comparisons qualify the statistical implementation. The published cohorts, source version, and prior settings are only partly known, and small within-group segment counts limit demographic interpretation.")
    (root/"STUDY-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    compare(p.parse_args().root.resolve())
