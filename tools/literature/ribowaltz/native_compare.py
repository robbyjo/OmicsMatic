"""Compare native footprints, offsets and frame tables with the measured mouse data supplied by riboWaltz."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import subprocess


def sha(path):
    digest=hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",newline="") as stream:
        yield from csv.DictReader(stream,delimiter="\t")


def numeric(v):
    return None if v in {"NA","NaN",""} else float(v)


def compare_offsets(actual,oracle):
    read=lambda p:{(r["sample"],int(r["length"])):r for r in rows(p)}
    a,b=read(actual),read(oracle)
    assert a.keys()==b.keys()
    maximum=0
    for k in a:
        anchor="stop" if "around_stop" in a[k] else "start"
        assert a[k]["around_"+anchor]==b[k]["around_"+anchor]
        for field in ["total_percentage",anchor+"_percentage","offset_from_5","offset_from_3",
                      "corrected_offset_from_5","corrected_offset_from_3"]:
            v,w=numeric(a[k][field]),numeric(b[k][field])
            if v is None or w is None: assert v==w,(k,field)
            else: maximum=max(maximum,abs(v-w))
    assert maximum<1e-10,maximum
    return len(a),maximum


def compare_frames(actual,oracle,keys):
    read=lambda p:{tuple(r[k] for k in keys):r for r in rows(p)}
    a,b=read(actual),read(oracle)
    assert a.keys()==b.keys(),(actual.name,len(a),len(b),list(a.keys()-b.keys())[:3],list(b.keys()-a.keys())[:3])
    err=0
    for k in a:
        assert int(a[k]["count"])==int(b[k]["count"]),(k,a[k],b[k])
        err=max(err,abs(float(a[k]["scaled_count"])-float(b[k]["scaled_count"])))
    assert err<1e-10,err
    return len(a),err


def compare_sites(actual,oracle):
    identity=["sample","transcript","end5","psite","end3","length","cds_start","cds_stop",
              "psite_from_start","psite_from_stop","psite_region"]
    count=0
    for a,b in itertools.zip_longest(rows(actual),rows(oracle)):
        assert a is not None and b is not None
        assert all(a[k]==b[k] for k in identity),(count,a,b)
        assert int(a["asite"])==int(b["psite"])+3 and int(a["esite"])==int(b["psite"])-3
        count+=1
    return count


def end_counts(input_path,output):
    expected={}
    for r in rows(input_path):
        g=expected.setdefault((r["sample"],int(r["length"])),[0]*7)
        g[0]+=1
        start,stop=int(r["cds_start"]),int(r["cds_stop"])
        for j,field in enumerate(["end5","end3"]):
            p=int(r[field])
            if start and start<=p<=stop: g[1+3*j+(p-start)%3]+=1
    seen={}
    for r in rows(output):
        seen[(r["sample"],int(r["length"]))]=[int(r["reads"]),*[int(r[f"end{side}_frame{f}"]) for side in [5,3] for f in range(3)]]
    assert expected==seen
    return sum(x[0] for x in seen.values())

def main(args):
    root=args.stage.resolve();jar=args.jar.resolve();dest=root/args.dest;dest.mkdir()
    inp=root/"input"
    specs={"mouse-default":[],"mouse-flank9":["--flanking","9"],"mouse-periodic":["--length-filter","periodicity"],
           "mouse-deposited":["--offsets",str(inp/"deposited.tsv")],"mouse-bands":[]}
    report={}
    for case,opts in specs.items():
        target=dest/case
        ref=root/"direct"/case
        file=inp/("bands.tsv.gz" if case=="mouse-bands" else "reads.tsv.gz")
        apply=case=="mouse-deposited";op="apply" if apply else "profile"
        subprocess.run(["java","-Xmx3g","-jar",str(jar),"ribowaltz",op,"--reads",str(file),
                        "--annotation",str(inp/"annotation.tsv"),*opts,"--out",str(target)],check=True)
        if not apply:
            offset_rows,off_diff=compare_offsets(target/"offsets.tsv",ref/"offsets.tsv")
            source=list(rows(ref/"consensus.tsv"));native=list(rows(target/"best-offsets.tsv"))
            assert len(source)==len(native)
            for a,b in zip(native,source):
                assert a["sample"]==b["sample"] and a["extremity"]==b["extremity"].replace("'","") and int(a["offset"])==int(b["offset(nts)"])
        else:
            offset_rows,off_diff=compare_offsets(inp/"deposited.tsv",ref/"offsets.tsv")
        sites=compare_sites(target/"sites.tsv",ref/"sites.tsv.gz")
        frames,diff_l=compare_frames(target/"frames.tsv",ref/"frames.tsv",["sample","length","region","frame"])
        regions,diff_r=compare_frames(target/"region-frames.tsv",ref/"region-frames.tsv",["sample","region","frame"])
        report[case]=dict(input_reads=end_counts(file,target/"lengths.tsv"),offset_rows=offset_rows,
            offset_origin="deposited table supplied to apply" if apply else "inferred from observations",
            max_offset_table_difference=off_diff,matched_site_rows=sites,matched_site_fields_per_row=11,
            asite_esite_coordinates_checked=True,per_length_frame_rows=frames,regional_frame_rows=regions,
            max_absolute_frame_percentage_difference=max(diff_l,diff_r))
        print(case,sites,"sites",frames,"frame rows",flush=True)
    a={(r["sample"],r["length"]):r for r in rows(inp/"deposited.tsv")}
    b={(r["sample"],r["length"]):r for r in rows(dest/"mouse-default/offsets.tsv")}
    shared=set(a)&set(b)
    changed=sum(any(numeric(a[k][c])!=numeric(b[k][c]) for c in ("corrected_offset_from_5","corrected_offset_from_3")) for k in shared)
    receipt=dict(status="PASS",jar_sha256=sha(jar),original="riboWaltz 2.0, bundled measured mouse reads and mm81cdna annotation",
        cases=report,shared_deposited_and_reestimated_lengths=len(shared),lengths_with_different_corrected_offsets=changed,
        input_sha256={p.name:sha(p) for p in sorted(inp.iterdir()) if p.is_file()})
    with (dest/"comparison.json").open("x") as stream:
        json.dump(receipt,stream,indent=2);stream.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("--dest",default="native")
    main(p.parse_args())
