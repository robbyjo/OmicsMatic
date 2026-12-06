"""Compare native copy-number profiles with the capped Firehose MATLAB segments and marker-level published statistics.

Only aggregate checks are written to the JSON receipt. Keep private sample-level staging on the analysis host.
This reader explicitly binds the numeric structures to Broad's published SNP6 BRCA 2016-01-28 archive.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


def words(dataset):
    a = dataset[:]
    ensure(a.ndim == 2 and a.max() < 128, "Expected a fixed-width ASCII MATLAB character matrix")
    return np.ascontiguousarray(a.T.astype("u1")).view("S" + str(a.shape[0])).ravel()


class Source:
    def __init__(self, filename):
        with h5py.File(filename) as f:
            self.chrom = f["D/chrn"][0].astype("i4")
            self.pos = f["D/pos"][0].astype("i8")
            self.ids = words(f["D/marker"])
            self.names = words(f["D/sdesc"])
            self.vals = f["#refs#/o"][0]
            sparse = f["#refs#/p"]
            self.runs = sparse["ir"][:].astype("i8")
            self.pointers = sparse["jc"][:].astype("i8")
            indices = sparse["data"][:]
            ensure(int(f["D/islog"][0, 0]) == 0 and int(sparse.attrs["MATLAB_sparse"]) == len(self.pos), "Expected capped absolute copy changes")
            ensure(np.array_equal(indices, np.arange(1, len(indices) + 1)), "Unexpected compressed value numbering")
        self.chr_starts = np.r_[0, np.flatnonzero(np.diff(self.chrom)) + 1, len(self.pos)]
        ensure((len(self.pos), len(self.names), len(self.vals)) == (1553228, 1080, 182602), "Unexpected release dimensions")
        ensure(len(np.unique(self.names)) == 1080 and len(self.runs) == len(self.vals) and np.isfinite(self.vals).all(), "Invalid samples or runs")
        ensure(len(self.pointers) == len(self.names) + 1 and self.pointers[-1] == len(self.vals), "Invalid sparse column pointers")
        ensure(np.all(self.runs[self.pointers[:-1]] == 0), "Each sample must cover the first marker")
        repeats = np.r_[False, (np.diff(self.chrom) == 0) & (np.diff(self.pos) == 0)]
        ensure(not repeats[self.runs].any(), "A single genomic coordinate has distinct states for this sample")
        ensure(all(np.all(np.diff(self.pos[start:end]) >= 0) for start, end in zip(self.chr_starts, self.chr_starts[1:])), "Markers out of order")

    def numeric_oracle(self):
        """Get original segment contributions exactly once in independent marker-index space."""
        n = len(self.pos)
        counts = np.zeros((2, n), dtype="i4")
        sums = np.zeros((2, n))
        for a, b in zip(self.pointers, self.pointers[1:]):
            ix = self.runs[a:b]
            ensure(np.all(np.diff(ix) > 0), "Repeated run starts in one specimen")
            for k, sign in enumerate((1, -1)):
                y = self.vals[a:b] * sign
                hit = y > 0.1
                weight = np.where(hit, y, 0)
                counts[k, ix] += np.diff(hit.astype("i4"), prepend=0)
                sums[k, ix] += np.diff(weight, prepend=0.)
        counts = np.cumsum(counts, axis=1)
        sums = np.cumsum(sums, axis=1)
        means = np.full(sums.shape, np.nan)
        np.divide(sums, counts, where=counts>0, out=means)
        ensure(np.min(counts) >= 0 and np.max(counts) <= len(self.names), "Invalid event counts")
        return counts, means


def write_inputs(src, out):
    out.mkdir()
    with (out / "markers.tsv").open("x") as f:
        for name, chrom, bp in zip(src.ids, src.chrom, src.pos):
            print(name.decode("ascii").strip(), chrom, bp, sep="\t", file=f)
    nseg = 0
    with (out / "segments.tsv").open("x") as f:
        print("Sample\tChromosome\tStart.bp\tEnd.bp\tNum.Markers\tSeg.CN", file=f)
        for i, sample in enumerate(src.names):
            a, b = src.pointers[i:i+2]
            starts = src.runs[a:b]
            idx = np.union1d(starts, src.chr_starts)
            for left, right in zip(idx, idx[1:]):
                value = src.vals[a + np.searchsorted(starts, left, "right") - 1]
                print(sample.decode("ascii").strip(), src.chrom[left], src.pos[left], src.pos[right-1], right-left, repr(float(value)), sep="\t", file=f)
                nseg += 1
    return nseg


def stats(original, scores, src, counts, means):
    mat = loadmat(original, variable_names=["q", "t_amp", "t_del"], squeeze_me=True)
    ensure(mat["t_amp"] == .1 and mat["t_del"] == .1, "Published thresholds differ")
    ans = {}
    for k, direction in enumerate(("Amp", "Del")):
        q = np.asarray(mat["q"][k]).ravel()
        ensure(q.shape == src.pos.shape and np.isfinite(q).all() and np.min(q) > 0 and np.max(q) <= 1, "Invalid marker-level Q values")
        logq = -np.log10(q)
        summary = dict(interval_rows=0, intervals_without_markers=0, shared_boundary_marker_observations=0, distinct_markers_covered=0, covered_marker_observations=0, start_frequency_matches=0, start_amplitude_matches=0, start_q_matches=0, all_marker_frequency_matches=0, all_marker_amplitude_matches=0, all_marker_q_matches=0, marker_intervals_without_complete_amplitude_match=0, gscore_differs_from_frequency_times_mean=0, max_start_frequency_difference=0.,max_start_amplitude_difference=0.,max_start_q_difference=0.)
        seen = np.zeros(len(src.pos),dtype="u1")
        for r in scores:
            if r["Type"].strip() != direction:
                continue
            summary["interval_rows"] += 1
            text = r["Chromosome"].strip()
            chrom = 23 if text.upper()=="X" else int(text)
            i,j = src.chr_starts[chrom-1:chrom+1]
            ps=src.pos[i:j]
            left=i+np.searchsorted(ps,int(r["Start"]),"left");right=i+np.searchsorted(ps,int(r["End"]),"right")
            if left==right:
                summary["intervals_without_markers"]+=1
                continue
            summary["shared_boundary_marker_observations"] += int(np.count_nonzero(seen[left:right]))
            summary["covered_marker_observations"] += int(right-left)
            seen[left:right]=1
            freq=float(r["frequency"]);amp=float(r["average amplitude"]);ql=float(r["-log10(q-value)"])
            ef=np.abs(counts[k,left:right]/len(src.names)-freq)
            ea=np.abs(np.nan_to_num(means[k,left:right])-amp)
            eq=np.abs(logq[left:right]-ql)
            for which,err in (("frequency",ef),("amplitude",ea),("q",eq)):
                within = err<=0.50001e-6
                summary["start_"+which+"_matches"]+=int(within[0])
                summary["all_marker_"+which+"_matches"]+=int(np.count_nonzero(within))
                key="max_start_"+which+"_difference";summary[key]=max(summary[key],float(err[0]))
                if which=="amplitude":
                    summary["marker_intervals_without_complete_amplitude_match"]+=int(not within.all())
            summary["gscore_differs_from_frequency_times_mean"] += int(abs(float(r["G-score"])-freq*amp)>2e-6)
        summary["distinct_markers_covered"]=int(seen.sum())
        expected_rows = {"Amp":74776,"Del":18590}[direction]
        ensure(summary["interval_rows"]==expected_rows and summary["intervals_without_markers"]==0
               and summary["distinct_markers_covered"]==len(src.pos), "Incomplete original "+direction+" interval coverage")
        for component in ("frequency","amplitude"):
            ensure(summary["start_"+component+"_matches"]==expected_rows,
                   "The capped matrix does not reproduce every published "+direction+" interval-start "+component)
        if direction=="Amp":
            ensure(summary["all_marker_q_matches"]==len(src.pos),"Amplification q-vector differs from published intervals")
        ans[direction]=summary
    return ans


def native_table(path,src,counts,means):
    worst={"frequency":0.,"amplitude":0.}
    with path.open() as f:
        it=csv.DictReader(f,delimiter="\t")
        required="marker chromosome position n_cohort n_covered amp_count del_count amp_frequency del_frequency amp_mean del_mean".split()
        ensure(it.fieldnames==required,"Unexpected native marker profile header")
        rows=0
        for i,r in enumerate(it):
            ensure(i<len(src.pos) and r["marker"]==src.ids[i].decode().strip() and int(r["chromosome"])==src.chrom[i] and int(r["position"])==src.pos[i], "Original marker identity/order differs at row "+str(i+1))
            ensure(int(r["n_cohort"])==int(r["n_covered"])==len(src.names), "Original/Java complete cohort coverage differs")
            for k,d in enumerate(("amp","del")):
                n=int(counts[k,i])
                ensure(int(r[d+"_count"])==n,"Sample count differs")
                ef=abs(float(r[d+"_frequency"])-n/len(src.names))
                ensure(ef<1e-10,"Sample frequency differs")
                worst["frequency"]=max(worst["frequency"],ef)
                if n:
                    ea=abs(float(r[d+"_mean"])-means[k,i]);ensure(ea<1e-8,"Mean event amplitude differs")
                    worst["amplitude"]=max(worst["amplitude"],ea)
                else:
                    ensure(r[d+"_mean"]=="","Undefined mean should be blank")
            rows+=1
    ensure(rows==len(src.pos),"Truncated native profile")
    return dict(markers=rows,coverage_fields_equal=2*rows,event_counts_equal=2*rows,frequencies_compared=2*rows,means_compared_including_undefined=2*rows,maximum_absolute_differences=worst)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--capped",type=Path,required=True)
    cli.add_argument("--stats",type=Path,required=True)
    cli.add_argument("--scores",type=Path,required=True)
    cli.add_argument("--prepare",type=Path)
    cli.add_argument("--native",type=Path)
    cli.add_argument("--jar",type=Path)
    cli.add_argument("--out",required=True,type=Path)
    args=cli.parse_args()
    ensure((args.jar is None)==(args.native is None),"Native comparison requires both normal-entry output and producer JAR")
    src=Source(args.capped)
    ans=dict(status="PASS",assay="TCGA BRCA primary-tumor SNP6",source_markers=len(src.pos),samples=len(src.names),capped_segment_value_runs=len(src.vals),score_comparison_tolerance=0.50001e-6,duplicate_coordinate_markers=int(np.count_nonzero((np.diff(src.chrom)==0)&(np.diff(src.pos)==0))))
    if args.prepare:
        ans["source_segments_split_at_chromosome_boundaries"]=write_inputs(src,args.prepare)
    c,m=src.numeric_oracle()
    with args.scores.open() as f:
        ans["original_published_intervals"]=stats(args.stats,list(csv.DictReader(f,delimiter="\t")),src,c,m)
    if args.native:
        ans["native"]=native_table(args.native,src,c,m)
        with args.jar.open("rb") as f:ans["jar_sha256"]=hashlib.sha256(f.read()).hexdigest()
    with args.out.open("x") as f:json.dump(ans,f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
