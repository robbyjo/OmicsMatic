"""Build the prespecified GEUVADIS transcript contrast from published quantifications."""
from collections import Counter
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import requests

SHA = "d299298a82daf36f96f0506a36fa802bfddef1ff"
SOURCE = "https://raw.githubusercontent.com/mikelove/tximportData/" + SHA + "/inst/extdata/"
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
VARIANT = "https://rest.ensembl.org/variation/human/rs2248374?content-type=application/json;genotypes=1"
parser = argparse.ArgumentParser()
parser.add_argument("work",type=Path)
work = parser.parse_args().work.resolve()
refs = work / "refs"
refs.mkdir(exist_ok=True, parents=True)
inputs = work / "input"
inputs.mkdir(exist_ok=True)
records = []

def get(name, url):
    p = refs / name
    if not p.exists():
        r = requests.get(url,timeout=90)
        r.raise_for_status()
        temp = p.with_suffix(p.suffix + ".part")
        temp.write_bytes(r.content)
        temp.replace(p)
    raw = p.read_bytes()
    records.append(dict(file=name,url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
    return p

def read(path, sep="\t"):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter=sep))

def write(name, header, rows):
    with (inputs/name).open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

get("samples.txt",SOURCE+"samples.txt")
metadata = read(get("samples_extended.txt",SOURCE+"samples_extended.txt"))
panel = {x["sample"]:x for x in read(get("kg.panel",PANEL))}
snp = json.loads(get("rs2248374.json",VARIANT).read_text())
assert snp["name"]=="rs2248374"
genotypes = {x["sample"].split(":")[-1]:x["genotype"] for x in snp["genotypes"]
             if x["sample"].startswith("1000GENOMES:phase_3:")}
mapping = {r["TXNAME"]:r["GENEID"] for r in read(get("tx2gene.csv",SOURCE+"tx2gene.csv"),",")}
ids, groups, reads, tpm, depths = [],[],[],[],[]
for s in metadata:
    donor=s["Source.Name"]
    run=s["Comment.ENA_RUN."]
    assert s["Characteristics.population."]==panel[donor]["pop"]=="TSI"
    assert panel[donor]["gender"]=="female" and s["Performer"]=="UNIGE"
    gt=genotypes[donor]
    assert gt in ("A|A","A|G","G|A","G|G")
    ids.append(run)
    groups.append("AA" if gt=="A|A" else "G_carrier")
    table=read(get(run+".sf",SOURCE+"salmon/"+run+"/quant.sf"))
    assert len(table)==len(set(x["Name"] for x in table))
    reads.append({r["Name"]:float(r["NumReads"]) for r in table})
    tpm.append({r["Name"]:float(r["TPM"]) for r in table})
    depths.append(math.log2(sum(reads[-1].values())))
assert Counter(groups)=={"AA":2,"G_carrier":4}
expressed = [t for t,g in mapping.items() if g.startswith("E") and all(t in d for d in reads)]
ng = Counter(mapping[t] for t in expressed)
mean_tpm=Counter()
for t in expressed:
    mean_tpm[mapping[t]]+=sum(d[t] for d in tpm)/len(tpm)
features = sorted((mapping[t],t) for t in expressed if ng[mapping[t]]>=2 and mean_tpm[mapping[t]]>=1)
assert sum(g=="ERAP2" for g,t in features)==2
for name, values in [("counts.tsv",reads),("abundance.tsv",tpm)]:
    write(name,["gene_id","feature_id"]+ids,([g,t]+[d[t] for d in values] for g,t in features))
write("rounded.tsv",["gene_id","feature_id"]+ids,([g,t]+[round(d[t]) for d in reads] for g,t in features))
write("samples.tsv",["sample_id","condition","log_library_size"],zip(ids,groups,depths))
(work/"input-record.json").write_text(json.dumps(dict(status="PASS",source_revision=SHA,
    study="E-GEUV-1",snp="rs2248374",groups=dict(Counter(groups)),genes=len(set(g for g,t in features)),
    transcripts=len(features),selection="Gene symbol starts with E, two or more mapped RefSeq transcripts, cohort mean gene TPM >=1; keep every matched transcript.",sources=records),indent=2)+"\n")
print(len(features),"transcripts",len(set(g for g,t in features)),"genes",dict(Counter(groups)))
