"""Check the atlas's original donor crosswalk and restrict label reassignments within donor."""
import argparse,collections,csv,hashlib,itertools,json,re,zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
SOURCE="https://pmc-oa-opendata.s3.amazonaws.com/PMC9811898.1/41586_2022_5580_MOESM4_ESM.xlsx"
def run(root):
    workbook=root/"refs/atlas-supplement.xlsx"
    with zipfile.ZipFile(workbook) as z:
        ss=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows=[]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}sheetData/{*}row"):
            values={}
            for c in row:
                v=c.findtext("{*}v")
                values[re.sub(r"\d","",c.get("r"))]=ss[int(v)] if v is not None and c.get("t")=="s" else v
            rows.append(values)
    assert rows[2]["L"]=="PatientID"
    samples=json.loads((root/"STUDY-MATRIX.json").read_bytes())["samples"]
    pairs=collections.defaultdict(set)
    for i,s in enumerate(samples):
        title=s["source"].split("/")[-1].split("_",1)[1].removesuffix(".hg38.beta")
        matching=[r for r in rows if r.get("A")==title]
        assert len(matching)==1 and matching[0]["N"].strip().lower()=="healthy"
        lab=matching[0]["L"];assert lab not in {None,"","NA"};pairs[lab].add(i)
    assert len(pairs)==3 and all(len(p)==2 and min(p)<3<=max(p) for p in pairs.values())
    counts=[]
    for i,o in enumerate(itertools.combinations(range(1,6),2)):
        grp=set((0,*o))
        if not all(len(grp & p)==1 for p in pairs.values()):continue
        path=root/"direct/chr21-depth5.tsv" if grp=={0,1,2} else root/"partitions"/f"partition-{i}.tsv"
        with path.open() as f:
            count=sum(float(r[3])<.01 and abs(float(r[4]))>.1 and int(r[5])>=10 and int(r[2])>int(r[1]) for r in csv.reader(f,delimiter="\t"))
        counts.append((grp=={0,1,2},count))
    assert len(counts)==4 and sum(a for a,_ in counts)==1
    observed=next(n for obs,n in counts if obs)
    return dict(status="PASS",source=SOURCE,source_sha256=hashlib.sha256(workbook.read_bytes()).hexdigest(),source_bytes=workbook.stat().st_size,
        original_table="Table S1: Sample name, PatientID and Diagnosis",individuals=3,healthy_individuals=3,matched_specimens_per_individual=2,
        all_unique_within_donor_partitions=4,observed_strict_count=observed,mixed_strict_counts=sorted(n for obs,n in counts if not obs),
        partitions_as_extreme=sum(n>=observed for _,n in counts),scope="Each of three healthy people supplied a B-cell and a monocyte specimen. Complementary labels are equivalent for counts based on absolute effects. The ten unrestricted partitions additionally provide a descriptive sample-label check; four distinct within-donor partitions preserve pairing.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args()
    (a.root/"STUDY-PAIRING.json").write_text(json.dumps(run(a.root.resolve()),indent=2)+"\n")
