"""Fetch only the needed regional CpG count bytes from two published GRCh38 white-blood-cell WGBS profiles."""
import argparse,csv,hashlib,json,urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from study_index import req,out

SOURCES={
"GSM6810034":"GSM6810034_CNVS-NORM-WBC-110033253-WGBS-Rep1.hg38.beta",
"GSM6810035":"GSM6810035_CNVS-NORM-WBC-110033397-WGBS-Rep1.hg38.beta"}
def one(root,sample,inds):
    base=root/sample;base.mkdir(mode=0o700,exist_ok=True)
    url="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6810nnn/"+sample+"/suppl/"+SOURCES[sample]
    with urllib.request.urlopen(urllib.request.Request(url,headers={"Range":"bytes=0-1"}),timeout=45) as res:
        assert res.status==206 and res.headers["Content-Range"]=="bytes 0-1/58803590"
        stamp=res.headers.get("Last-Modified");assert len(res.read())==2
    intervals=[]
    for c,pos,k in inds:
        b=2*(k-1)
        if intervals and b-intervals[-1][1]<=16000 and b-intervals[-1][0]<100000:
            intervals[-1][1]=b+2;intervals[-1][2].append((c,pos,k))
        else: intervals.append([b,b+2,[(c,pos,k)]])
    def fetch(interval):
        a,b,rows=interval;buf=req(url,a,b);values=[]
        for c,pos,k in rows:
            offset=2*(k-1)-a;meth,depth=buf[offset:offset+2]
            assert meth<=depth
            values.append((c,pos,pos+1,100*meth//depth if depth else 0,meth,depth-meth))
        return values,dict(start=a,stop=b,sha256=hashlib.sha256(buf).hexdigest())
    with ThreadPoolExecutor(6) as pool:reads=list(pool.map(fetch,intervals))
    data=[d for group,_ in reads for d in group];meta=[r for _,r in reads]
    assert len(data)==len(inds)
    out(base/"source-cpg-counts.tsv",["chrom","start","end","display_percent","methylated","unmethylated"],data)
    # Coverage of 255 may include rescaling. Emit only positive, unsaturated counts.
    exact=[r for r in data if 0<r[4]+r[5]<255]
    with (base/"regional-sites.bedGraph").open("w") as h:
        h.write("track type=bedGraph description=\"Independent white-blood-cell WGBS, atlas CpG count pairs\"\n")
        for row in exact:h.write("\t".join(map(str,row))+"\n")
    (base/"range-manifest.json").write_text(json.dumps(dict(url=url,remote_last_modified=stamp,total_bytes=58803590,ranges=meta),indent=2)+"\n")
    return dict(sample=sample,url=url,total_source_bytes=58803590,last_modified=stamp,ranges=len(meta),source_range_bytes=sum(x['stop']-x['start'] for x in meta),
            regions=598,CpG_positions=len(data),zero_depth=sum(a[4]+a[5]==0 for a in data),saturated_depth_255_excluded=sum(a[4]+a[5]==255 for a in data),positive_unsaturated=len(exact),
            covered_above_30=sum(a[4]+a[5]>30 for a in exact),scope="Published wgbstools .beta has forward-C CpG dyad counts. Percent is floored to fit MethylDackel six-column layout; exact fractions remain available from the paired counts. Counts at 255 can be rescaled and are excluded.")
def run(root):
    indices=[(r["chrom"],int(r["start"]),int(r["cpg_index_1based"])) for r in csv.DictReader((root/"refs/regional-cpg-index.tsv").open(),delimiter="\t")]
    assert indices==sorted(indices,key=lambda t:t[2])
    results=[one(root,sample,indices) for sample in SOURCES]
    (root/"STUDY-ATLAS-PROFILES.json").write_text(json.dumps(dict(status="PASS",atlas_DOI="10.1038/s41586-022-05580-6",GEO_series="GSE186458",datasets=results,
                    beta_specification="https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/docs/beta_format.md",
                    dataset_role="External observed normal human white-blood-cell comparison at published P174 intervals."),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args();run(a.root)
