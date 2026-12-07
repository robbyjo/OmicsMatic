"""Prepare the actual ten submitted Danish archaeal bins and complete disjoint contig membership."""
import argparse
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path


def fasta(path):
    op=gzip.open if path.suffix==".gz" else open
    with op(path,"rt") as f:
        head=None
        parts=[]
        for line in f:
            if line.startswith(">"):
                if head is not None:
                    yield head,"".join(parts)
                head=line[1:].rstrip()
                parts=[]
            else:
                parts.append(line.strip())
        if head is not None:
            yield head,"".join(parts)


def n50(lengths):
    lengths=sorted(lengths,reverse=True)
    total=sum(lengths)
    acc=0
    for i,value in enumerate(lengths,1):
        acc+=value
        if 2*acc>=total:
            return value,i
    raise ValueError("Empty assembly")


def prepare(refs,prior,work):
    manifest=json.loads(prior.read_bytes())
    assert manifest["status"]=="PASS" and sha256(prior.read_bytes()).hexdigest()=="c57f02753e57c298212613a2ddaedb3c658957d51597db148ad40229d4b4b8a5"
    genomes=[r for r in manifest["objects"] if "accession" in r]
    assert len(genomes)==10 and all(r["scope"]=="Danish environmental soil Nitrosotalea genome" for r in genomes)
    selected=[r for r in manifest["objects"] if "accession" in r or r["name"] in {
        "P037-supplement-tables1-5.xlsx","P054-phylo-meta.tsv","P054-samples.csv","P054-nitrososphaeraceae-ENA.tsv","GTDB-ar53-r232.tsv.gz"}]
    assert len(selected)==15
    for r in selected:
        src=refs/r["name"]
        assert r["full_generation_readback_verified"] and r["generation"] and src.stat().st_size==r["bytes"] and sha256(src.read_bytes()).hexdigest()==r["sha256"]
    with (refs/"P054-nitrososphaeraceae-ENA.tsv").open() as f:
        ena={r["accession"]+".1":r for r in csv.DictReader(f,delimiter="\t") if r["scientific_name"]=="Nitrosotalea sp."}
    assert set(ena)=={r["accession"] for r in genomes}
    with (refs/"P054-samples.csv").open(encoding="utf-8-sig") as f:
        assert next(f).startswith("Supplementary Data 6")
        samples={r["fieldsample_barcode"]:r for r in csv.DictReader(f,delimiter=";")}
    with (refs/"P054-phylo-meta.tsv").open() as f:
        reps={r["bin"].strip("'") for r in csv.DictReader(f,delimiter="\t")}
    with gzip.open(refs/"GTDB-ar53-r232.tsv.gz","rt") as f:
        taxonomy={r["accession"][3:]:r for r in csv.DictReader(f,delimiter="\t") if r["accession"][3:] in ena}
    work.mkdir(parents=True,exist_ok=False)
    all_names=set()
    summaries=[]
    with (work/"pooled.fa").open("wb") as pool,(work/"truth.tsv").open("w",newline="") as t:
        tsv=csv.writer(t,delimiter="\t")
        tsv.writerow(["accession","sequence","original_contig","length"])
        for r in genomes:
            accession=r["accession"]
            row=ena[accession]
            assert row["environment_biome"]=="Soil" and row["study_accession"]=="PRJNA1071982"
            barcode,bin_number=row["isolate"].split("_ilm_asm_bin")
            sample=samples[barcode]
            assert sample["mfd_sampletype"].lower()=="soil" and sample["mfd_hab1"]==r["habitat"]
            author_bin=sample["internal_name"].removesuffix(".fastq.gz")+"."+bin_number
            gtdb=taxonomy[accession]
            assert gtdb["gtdb_taxonomy"].startswith("d__Archaea;") and ";g__Nitrosotalea;" in gtdb["gtdb_taxonomy"]
            source=refs/r["name"]
            raw=gzip.decompress(source.read_bytes())
            assert raw.endswith(b"\n")
            (work/(accession+".fa")).write_bytes(raw)
            pool.write(raw)
            lengths=[]
            old_names=set()
            for head,seq in fasta(source):
                name=head.split()[0]
                assert name not in all_names and "Nitrosotalea sp." in head and row["isolate"] in head
                contig=head.split(row["isolate"]+" ",1)[1].split(",",1)[0]
                assert contig.startswith("k127_") and contig not in old_names
                old_names.add(contig);all_names.add(name)
                lengths.append(len(seq));tsv.writerow([accession,name,contig,len(seq)])
            n,l=n50(lengths)
            refs_metrics={k:int(gtdb[k]) for k in ["genome_size","scaffold_count","n50_scaffolds"]}
            observed=dict(genome_size=sum(lengths),scaffold_count=len(lengths),n50_scaffolds=n)
            summaries.append(dict(accession=accession,author_bin=author_bin,author_representative=author_bin in reps,
                gtdb_species=gtdb["gtdb_taxonomy"].split(";")[-1],lengths=observed,gtdb_r232=refs_metrics,
                all_reference_lengths_match=(observed==refs_metrics),l50=l,below_1500=sum(x<1500 for x in lengths),
                below_1500_bp=sum(x for x in lengths if x<1500)))
    result=dict(status="PASS",source="Danish P054 soil Nitrosotalea",contigs=len(all_names),
                base_pairs=sum(r["lengths"]["genome_size"] for r in summaries),assemblies=summaries,
                pooled_fasta_sha256=sha256((work/"pooled.fa").read_bytes()).hexdigest(),truth_sha256=sha256((work/"truth.tsv").read_bytes()).hexdigest())
    (work/"inputs.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("refs","prior","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    d=prepare(a.refs,a.prior,a.out)
    print(d["contigs"],d["base_pairs"])
