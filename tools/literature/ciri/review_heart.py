"""Extract observed GSE198945 library detections and independently count the two condition axes."""
import argparse,csv,gzip,json,re
from collections import Counter
from pathlib import Path

def main(root):
    d=root/"data";d.mkdir(exist_ok=True);ref=root/"refs"
    lines=gzip.open(ref/"heart.soft.gz","rt").read().splitlines()
    meta={}
    for l in lines:
        if l.startswith("!Sample_title = "):sample=l.split(" = ",1)[1];meta[sample]={}
        if l.startswith("!Sample_characteristics_ch1 = "):
            k,v=l.split(" = ",1)[1].split(": ",1);meta[sample][k]=v
    with gzip.open(ref/"heart.csv.gz","rt") as counts, (d/"heart-detections.tsv").open("w") as dense, (d/"heart-samples.tsv").open("w") as groups:
        source=csv.reader(counts);headers=next(source);samples=headers[1:];assert set(samples)==set(meta) and len(samples)==len(meta)==40
        cohorts=[meta[s]["condition"].replace(" ","_") for s in samples];names=sorted(set(cohorts));patients=[re.search(r'_(C\d+|HF\d+)',s)[1] for s in samples]
        groups.write("sample\tcohort\n");dense.write("sample\tcirc_id\n")
        for sample,g in zip(samples,cohorts):groups.write(f"{sample}\t{g}\n")
        profile=Counter();marg=Counter();count=Counter();seen=set();zero=0;explicit=0
        for row in source:
            assert len(row)==len(headers) and row[0] not in seen;seen.add(row[0])
            classes=Counter();total=0
            for sample,g,text in zip(samples,cohorts,row[1:]):
                value=float(text);assert value>=0 and value.is_integer()
                if value:
                    classes[g]+=1;total+=value;dense.write(f"{sample}\t{row[0]}\n")
                    count[g]+=int(value);marg[sample]+=1
                elif text!="0":explicit+=1
            zero+=total==0;profile[tuple(classes[n] for n in names)]+=1
    hist=[dict(control_libraries=k[0],heart_failure_libraries=k[1],circles=v) for k,v in sorted(profile.items())]
    (d/"heart-histogram.json").write_text(json.dumps(hist,indent=2)+"\n")
    (d/"heart-marginals.json").write_text(json.dumps(marg,indent=2)+"\n")
    counts=Counter(cohorts)
    res=dict(status="PASS",accession="GSE198945",publication_pmid="37947656",source_ciriquant_version="1.2",genome="GRCh38, GENCODE 28",libraries=len(samples),condition_libraries=dict(counts),distinct_sample_labels_after_removing_plate_and_library_suffix=len(set(patients)),repeated_label_count=sum(j>1 for j in Counter(patients).values()),circles=len(seen),positive_library_circle_cells=sum(marg.values()),total_bsj_counts=dict(count),min_positive_per_library=min(marg.values()),max_positive_per_library=max(marg.values()),zero_loci=zero,explicit_float_zero_cells=explicit,source_marginals={names[i]:sum(v for k,v in profile.items() if k[i]>0) for i in range(2)},positive_in_both=sum(v for k,v in profile.items() if min(k)>0),claims="Recurrence is counted across deposited libraries. One normalized control identifier has two libraries. The paper design describes 20 controls and 20 cases. Individual GTF, FSJ, ratios and total library depths are not in this deposited count matrix.")
    (root/"REVIEW-CARDIAC.json").write_text(json.dumps(res,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("root",type=Path);main(a.parse_args().root)
