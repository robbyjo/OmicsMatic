"""Compare OmicsMatic with unmodified scHiCluster 1.3.2 imputation on deterministic structural controls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


RESOLUTION = 10_000
CHROMS = {"chr1": 264_197, "chr2": 90_123, "chrX": 31_117, "chrM": 6_500}
# File, chromosome selection, original options. None selects all chromosomes in file order.
CASES = {
    "default": ("single.cool", "chr1", {}),
    "whole_multichrom": ("single.cool", None, {}),
    "float_counts": ("fractional.cool", "chr1", {}),
    "mcool_level_20k": ("zoom.mcool::/resolutions/20000", "chr1", {"pad":0}),
    "asymmetric_square": ("square.cool", "chr1", {"pad":0,"rp":0.65}),
    "logscale": ("single.cool", "chr1", {"logscale":True}),
    "no_gaussian": ("single.cool", "chr1", {"pad":0}),
    "different_sigma": ("single.cool", "chr1", {"pad":2, "std":2}),
    "fractional_kernel_api": ("single.cool", "chr1", {"pad":1.5, "std":0.8}),
    "whole_restart_one": ("single.cool", "chr1", {"rp":1, "window_size":50_000, "step_size":20_000}),
    "fixed_iteration_cap": ("single.cool", "chr1", {"rp":0.17, "tol":1e-30}),
    "window_equal_length": ("single.cool", "chr1", {"window_size":270_000, "step_size":30_000}),
    "chunk_exact": ("single.cool", "chr1", {"window_size":90_000, "step_size":30_000}),
    "chunk_remainder": ("single.cool", "chr1", {"window_size":80_000, "step_size":30_000}),
    "chunk_cutoff": ("single.cool", "chr1", {"window_size":95_000, "step_size":36_000, "min_cutoff":0.037}),
    "chunk_diagonal": ("single.cool", "chr1", {"window_size":70_000, "step_size":30_000, "output_dist":0}),
    "dist_floor": ("single.cool", "chr2", {"output_dist":22_500}),
    "empty_contacts": ("single.cool", "chrX", {}),
    "one_bin": ("single.cool", "chrM", {}),
    "strict_cutoff_equal_one": ("single.cool", "chrM", {"min_cutoff":1}),
    "zero_surviving_entries": ("single.cool", "chr2", {"min_cutoff":1.1}),
    "scool_first": ("cells.scool::/cells/CellA", "chr2", {"pad":0,"rp":1}),
    "scool_second": ("cells.scool::/cells/CellB", "chr2", {"pad":0,"rp":1}),
}
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONNOUSERSITE="1")


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for data in iter(lambda:f.read(1048576), b""):
            h.update(data)
    return h.hexdigest()


def inputs(source):
    import cooler
    import numpy as np
    import pandas as pd
    source.mkdir(parents=True, exist_ok=False)
    bins = cooler.binnify(pd.Series(CHROMS), RESOLUTION)
    offsets = {name:i for i,name in enumerate(bins.chrom) if i==0 or bins.chrom.iat[i-1] != name}
    records = {}
    for chrom, n in (("chr1",27), ("chr2",10)):
        begin = offsets[chrom]
        for i in range(n):
            # Deliberately include strong self contacts, isolated rows and multiple offset bands.
            records[begin+i,begin+i] = 21 + i
            for shift in (1,2,4,5,11):
                j=i+shift
                if j<n and i not in (4,17) and j not in (4,17) and (i+j+shift)%4:
                    records[begin+i,begin+j] = 1+(13*i+7*j)%23
    records[1,offsets["chr2"]+2] = 12345   # A trans contact must never enter cis imputation.
    records[offsets["chrM"],offsets["chrM"]] = 79
    frame = pd.DataFrame([(i,j,c) for (i,j),c in sorted(records.items())],
                         columns=["bin1_id","bin2_id","count"])
    cooler.create_cooler(str(source/"single.cool"), bins, frame, ordered=True)
    fp = frame.copy()
    fp["count"] = (fp["count"].astype(float)+0.3)*1.13
    cooler.create_cooler(str(source/"fractional.cool"), bins, fp, ordered=True, dtypes={"count":np.float64})
    cooler.zoomify_cooler([str(source/"single.cool")],str(source/"zoom.mcool"),[10_000,20_000],100_000,nproc=1)
    zoom=cooler.Cooler(str(source/"zoom.mcool")+"::/resolutions/20000")
    assert zoom.binsize==20_000 and cooler.fileops.is_multires_file(str(source/"zoom.mcool"))
    lower=pd.DataFrame([(2,0,77),(4,1,15),(8,3,123)],columns=frame.columns)
    square=pd.concat([frame,lower]).sort_values(["bin1_id","bin2_id"])
    cooler.create_cooler(str(source/"square.cool"),bins,square,symmetric_upper=False,ordered=True)
    sq=cooler.Cooler(str(source/"square.cool")).matrix(balance=False).fetch("chr1")
    assert sq[2,0]==77 and sq[0,2]!=sq[2,0] and sq[8,3]==123
    alt=frame.loc[(frame.bin1_id+frame.bin2_id)%3!=0].copy()
    cooler.create_scool(str(source/"cells.scool"), bins, {"CellA":frame,"CellB":alt}, ordered=True)


def writer(output):
    import numpy as np
    import pandas as pd
    from scipy.sparse import csr_matrix
    from schicluster.cool import write_coo
    output.mkdir()
    cases=[("default",csr_matrix([[0,2,0],[0,0,7],[0,0,1]],dtype=np.float32),5_000_000),
           ("chunk",csr_matrix(np.arange(9,dtype=np.float64).reshape(3,3)),2),
           ("empty",csr_matrix((3,3),dtype=np.float32),5_000_000),
           ("empty_unchunked",csr_matrix((3,3),dtype=np.float32),None)]
    review={}
    for name,matrix,chunk in cases:
        p=output/(name+".hdf")
        write_coo(str(p),matrix,chunk_size=chunk)
        with pd.HDFStore(p,mode="r") as h:
            parts=[{"key":k,"rows":len(h[k]),"columns":list(h[k].columns),
                    "dtypes":[str(t) for t in h[k].dtypes],"format":h.get_storer(k).format_type} for k in h.keys()]
        review[name]=parts
    assert [v["rows"] for v in review["chunk"]]==[2,2,2,2] and not review["empty"]
    assert review["default"][0]["dtypes"]==["int32","int32","float32"]
    assert review["default"][0]["format"]=="fixed" and review["empty_unchunked"][0]["rows"]==0
    return review


def run_original(source, path):
    import cooler
    import pandas as pd
    from schicluster.cool import aggregate_chromosomes
    from schicluster.impute.impute_chromosome import impute_chromosome
    import schicluster
    if schicluster.__version__!="1.3.2":
        raise ValueError("Expected original scHiCluster 1.3.2")
    path.mkdir(exist_ok=False)
    exe=Path(sys.executable).with_name("hic-internal")
    info={}
    for name,(file,chosen,opts) in CASES.items():
        out=path/name
        out.mkdir()
        options=[]
        for k,v in opts.items():
            options.append("--"+k)
            if v is not True:
                options.append(str(v))
        resolution=int(cooler.Cooler(str(source/file)).binsize)
        chroms=[chosen] if chosen else list(CHROMS)
        with (out/"original.log").open("w") as log:
            for chrom in chroms:
                hdf=out/(chrom+".hdf")
                if name=="fractional_kernel_api":
                    # The source function accepts floats, the 1.3.2 command-line parser uses integer pad/std.
                    impute_chromosome(str(source/file),chrom,resolution,str(hdf),**opts)
                else:
                    args=[str(exe),"impute-chromosome","--scool_url",str(source/file),"--chrom",chrom,
                          "--resolution",str(resolution),"--output_path",str(hdf),*options]
                    subprocess.run(args,env=ENV,stdout=log,stderr=subprocess.STDOUT,check=True)
        lens=out/"chrom.sizes"
        lens.write_text("".join(f"{c}\t{CHROMS[c]}\n" for c in chroms))
        aggregate_chromosomes(str(lens),resolution,str(out),str(out/"original.cool"))
        keys={}
        for c in chroms:
            with pd.HDFStore(out/(c+".hdf"),mode="r") as h:
                keys[c]=[{"key":k,"rows":len(h[k]),"dtype":str(h[k]["count"].dtype)} for k in h.keys()]
        info[name]={"original_entry":"impute_chromosome Python API" if name=="fractional_kernel_api" else "hic-internal impute-chromosome",
                    "source":file,"resolution":resolution,"chromosomes":chroms,"options":opts,"writer_chunks":keys}
    info["write_coo"]=writer(path/"writer-controls")
    (path/"ORIGINAL.json").write_text(json.dumps(info,indent=2)+"\n")


def cooler_queries(actual,expected,bins,pixel):
    import cooler
    import h5py
    import numpy as np

    resolved=Path(actual.filename)
    assert cooler.fileops.is_cooler(str(resolved)), f"Cooler 0.8.11 did not recognize {resolved.name}"
    assert actual._is_symm_upper, "Cooler did not enable symmetric upper storage"
    with h5py.File(resolved,"r") as f,h5py.File(expected.filename,"r") as ref:
        for attr,value in {"format":"HDF5::Cooler","bin-type":"fixed","storage-mode":"symmetric-upper"}.items():
            assert isinstance(f.attrs[attr],str) and f.attrs[attr]==value, (attr,repr(f.attrs[attr]))
        chrom_counts=np.array([sum(bins.chrom==c) for c in actual.chromnames],dtype=np.int64)
        pixel_counts=np.bincount(np.asarray(pixel.bin1_id,dtype=np.int64),minlength=len(bins))
        for key,counts in [("chrom_offset",chrom_counts),("bin1_offset",pixel_counts)]:
            values=f["indexes/"+key][:]
            assert values.dtype.kind in "iu"
            np.testing.assert_array_equal(values,np.r_[0,counts.cumsum()])
            np.testing.assert_array_equal(values,ref["indexes/"+key][:])
    queried=[]
    for chrom,length in actual.chromsizes.items():
        endpoint=min(int(length),5*int(actual.binsize))
        start=int(actual.binsize) if endpoint>3*actual.binsize else 0
        a=(chrom,0,endpoint); b=(chrom,start,endpoint)
        for left,right in [(a,a),(b,a)]:
            m=actual.matrix(balance=False).fetch(left,right)
            e=expected.matrix(balance=False).fetch(left,right)
            np.testing.assert_allclose(m,e,rtol=2e-5,atol=2e-6)
            if left==right:
                np.testing.assert_array_equal(m,m.T)
            queried.append({"left":left,"right":right,"entries_compared":int(m.size)})
    return {"recognized_by_cooler":True,"scalar_text_attributes_decoded":True,
            "bin1_and_chrom_offsets_exact":True,"matrix_queries":queried}


def compare(source, original, jar, result):
    import cooler
    import numpy as np
    import pandas as pd
    result.mkdir(exist_ok=False)
    info=json.loads((original/"ORIGINAL.json").read_bytes())
    cases={}
    for name,(file,chosen,opts) in CASES.items():
        out=result/name
        argv=["java","-jar",str(jar),"schicluster","impute","--input",str(source/file),"--out",str(out)]
        if name=="mcool_level_20k":
            argv+=["--resolution","20000"]
        if chosen:
            argv+=["--chromosome",chosen]
        for k,v in opts.items():
            argv.append("--"+k.replace("_","-"))
            if v is not True:
                argv.append(str(v))
        with (result/(name+".log")).open("w") as log:
            subprocess.run(argv,env=ENV,stdout=log,stderr=subprocess.STDOUT,check=True)
        actual=cooler.Cooler(str(out/"results/imputed.cool"))
        expected=cooler.Cooler(str(original/name/"original.cool"))
        bins=actual.bins()[:]
        for column in ("chrom","start","end"):
            np.testing.assert_array_equal(bins[column].to_numpy(),expected.bins()[:][column].to_numpy())
        def ordered(frame):
            return frame.sort_values(["bin1_id","bin2_id"]).reset_index(drop=True)
        pixel, epixel=ordered(actual.pixels()[:]),ordered(expected.pixels()[:])
        np.testing.assert_array_equal(pixel.iloc[:,:2].to_numpy(),epixel.iloc[:,:2].to_numpy())
        chroms=info[name]["chromosomes"]
        chunks=[]
        for chrom in chroms:
            offset=expected.extent(chrom)[0]
            with pd.HDFStore(original/name/(chrom+".hdf"),mode="r") as h:
                for k in h.keys():
                    chunk=h[k]
                    chunk.loc[:,["bin1_id","bin2_id"]]+=offset
                    chunks.append(chunk)
        direct=ordered(pd.concat(chunks) if chunks else pd.DataFrame(columns=["bin1_id","bin2_id","count"]))
        np.testing.assert_array_equal(direct.iloc[:,:2].to_numpy(),pixel.iloc[:,:2].to_numpy())
        v=pixel["count"].to_numpy(dtype=float)
        original_values=direct["count"].to_numpy(dtype=float)
        aggregated=epixel["count"].to_numpy(dtype=float)
        np.testing.assert_allclose(v,original_values,rtol=2e-5,atol=2e-6)
        np.testing.assert_allclose(v,aggregated,rtol=2e-5,atol=2e-6)
        cases[name]={**info[name],"bins":len(bins),"pixels":len(v),"direct_hdf_max_abs_error":float(np.max(abs(v-original_values))) if len(v) else 0,
                     "merged_cool_max_abs_error":float(np.max(abs(v-aggregated))) if len(v) else 0,
                     "coordinates_and_bin_boundaries_exact":True,**cooler_queries(actual,expected,bins,pixel)}
    report=dict(jar_sha256=digest(jar),original_version="1.3.2",comparisons=cases,writer_controls=info["write_coo"],
                absolute_tolerance=2e-6,relative_tolerance=2e-5,source_files={p.name:digest(p) for p in sorted(source.iterdir())})
    (result/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="action",required=True)
    prep=sp.add_parser("inputs");prep.add_argument("source",type=Path)
    orig=sp.add_parser("original");orig.add_argument("source",type=Path);orig.add_argument("output",type=Path)
    comp=sp.add_parser("compare");comp.add_argument("source",type=Path);comp.add_argument("original",type=Path)
    comp.add_argument("jar",type=Path);comp.add_argument("output",type=Path)
    a=p.parse_args()
    if a.action=="inputs":inputs(a.source.resolve())
    elif a.action=="original":run_original(a.source.resolve(),a.output.resolve())
    else:compare(a.source.resolve(),a.original.resolve(),a.jar.resolve(),a.output.resolve())
