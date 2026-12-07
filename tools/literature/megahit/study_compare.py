"""Check MEGAHIT's reported study inputs and its original contig filter on released soil assemblies."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def source_table(path):
    ns="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with ZipFile(path) as z:
        strings=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        root=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        rows=[]
        for row in root.iter(ns+"row"):
            fields={}
            for c in row.findall(ns+"c"):
                val=c.findtext(ns+"v")
                if val is not None:
                    fields[c.get("r").rstrip("0123456789")]=strings[int(val)] if c.get("t")=="s" else val
            name=fields.get("C","")
            match=re.fullmatch(r"(P\d+C\d{3})(\d{4})?(Cat)?_(?:bin\.\d+(?:_sub)?|cluster_\d+|maxbin\.\d+|metabat\.\d+)\.mod2",name)
            if match:rows.append((match.group(1),match.group(0).split("_")[0],int(fields["E"]),float(fields["F"]),int(fields["H"])))
        qc=ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
        sequenced,pseudoaligned,qc_ids=[],[],set()
        n_samples=Counter()
        for row in qc.iter(ns+"row"):
            d={c.get("r").rstrip("0123456789"):(strings[int(c.findtext(ns+"v"))] if c.get("t")=="s" else c.findtext(ns+"v"))
               for c in row.findall(ns+"c") if c.findtext(ns+"v") is not None}
            if not re.fullmatch(r"P\d+C\d+",d.get("C","")):continue
            assert d["C"] not in qc_ids
            qc_ids.add(d["C"]);count=0
            for read,mapped in zip("DGJMPS","EHKNQT"):
                if not d.get(read,"").isdigit():
                    assert not d.get(mapped,"").isdigit()
                    continue
                obs,hit=int(d[read]),int(d[mapped]);assert 0<=hit<=obs
                sequenced.append(obs);pseudoaligned.append(hit);count+=1
            n_samples[count]+=1
        assert len(qc_ids)==118 and n_samples=={5:1,6:117}
    assert len(rows)==1000
    return dict(reported_coassemblies=118,reported_samples_per_participant=[7,8],published_QC_participants=len(qc_ids),
                published_QC_visits=len(sequenced),weekly_samples_per_participant=dict(sorted(n_samples.items())),
                paired_read_counts_sum=sum(sequenced),pseudoaligned_read_counts_sum=sum(pseudoaligned),
                published_QC_visit_weeks=[0,2,4,8,12,16],source_MAG_prefixes_matching_QC_roster=len({r[0] for r in rows}&qc_ids),published_final_MAGs=len(rows),
                literal_designation_prefixes=len({r[1] for r in rows}),distinct_first_three_C_digits=len({r[0] for r in rows}),
                downstream_contigs=sum(r[2] for r in rows),downstream_total_reported_kb=sum(r[3] for r in rows),
                reported_MAG_N50_range_bp=[min(r[4] for r in rows),max(r[4] for r in rows)],
                scope="The table covers selected final MAGs. The source supplies differing designation suffixes. Their prefixes do not establish a participant-to-assembly crosswalk.",
                inferred_assembly_N50=False,clinical_sequences_read=0)


def source_workbook(path):
    ns="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with ZipFile(path) as z:
        strings=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result={}
        names={}
        with z.open("xl/worksheets/sheet1.xml") as sheet:
            for _,r in ET.iterparse(sheet,events=["end"]):
                if r.tag!=ns+"row":continue
                values={}
                for c in r.findall(ns+"c"):
                    val=c.findtext(ns+"v","")
                    col=c.get("r").rstrip("0123456789")
                    if val:values[col]=strings[int(val)] if c.get("t")=="s" else val
                if not names:names=values
                elif values.get("A"):
                    ident=values["A"]
                    assert ident not in result
                    result[ident]={names[k]:v for k,v in values.items() if k in names}
                r.clear()
    return result


def integer(value):
    if value in ("","NA",None):return None
    try:n=Decimal(value)
    except InvalidOperation:return None
    return int(n) if n==int(n) else None


def roster(path):
    with path.open(encoding="utf-8-sig") as f:
        assert next(f).startswith("Supplementary Data 6")
        rows=list(csv.DictReader(f,delimiter=";"))
    cov=lambda field:{r["fieldsample_barcode"] for r in rows if r[field]}
    s,a=cov("Metagenome"),cov("Metagenome_assembly")
    assert len(s)==10683 and len(a)==10689
    assert len(a)==len({r["Metagenome_assembly"] for r in rows if r["Metagenome_assembly"]})
    ints=["before_total_reads","after_total_reads","before_total_bases","after_total_bases"]
    book=source_workbook(path.with_name("P054-metadata-source.xlsx"))
    assert {r["fieldsample_barcode"] for r in rows}==set(book)
    assert all(r[k]==book[r["fieldsample_barcode"]].get(k,"") for r in rows for k in ["Metagenome","Metagenome_assembly"])
    totals={k:sum(integer(r.get(k)) or 0 for r in book.values()) for k in ints}
    mismatch={k:sum(integer(r[k])!=integer(book[r["fieldsample_barcode"]].get(k)) for r in rows) for k in ints}
    row_mismatches=sum(any(integer(r[k])!=integer(book[r["fieldsample_barcode"]].get(k)) for k in ints) for r in rows)
    return dict(field_sample_rows=len(rows),sequenced_accessions=len(s),named_assembly_files=len(a),
                both=len(s&a),named_assembly_only=len(a-s),sequenced_only=len(s-a),reported_used_for_genome_recovery=10042,
                full_assembly_lengths_column=False,source_workbook_library_totals=totals,
                distinct_source_workbook_QC_profiles=sum(integer(r.get("before_total_reads")) is not None for r in book.values()),
                published_CSV_rows_with_differing_QC_fields=row_mismatches,QC_mismatches_by_field=mismatch,
                source_workbook_to_publisher_accession_and_filename_pairs_equal=len(rows)),{r["fieldsample_barcode"]:r for r in rows}


def records(data):
    return [(p.split(b"\n",1)[0],b"".join(p.split(b"\n")[1:])) for p in data.split(b">")[1:]]


def measures(records):
    lengths=sorted((len(s) for _,s in records),reverse=True)
    n=len(lengths);total=sum(lengths);acc=0
    for length in lengths:
        acc+=length
        if 2*acc>=total:break
    return dict(contigs=n,total_bases=total,shortest=lengths[-1],longest=lengths[0],mean_length=total/n,n50=length)


def ncbi_stats(path):
    d={}
    for line in path.read_text().splitlines():
        if line.startswith("# Assembly method:"):d["method"]=line.split(": ",1)[1]
        if line.startswith("# Sequencing technology:"):d["tech"]=line.split(": ",1)[1]
        fields=line.split("\t")
        if fields[:4]==["all"]*4 and fields[4] in {"contig-count","total-length","contig-N50"}:
            d[fields[4]]=int(fields[5])
    return d


def run(command):
    return subprocess.run([str(c) for c in command],capture_output=True,check=True)


def compare(jar,core,refs,manifest,work):
    result,all_ids=[],Counter()
    numbers=Counter()
    sample_roster,samples=roster(refs/"P054-samples.csv")
    for r in (r for r in manifest["objects"] if r.get("accession")):
        acc=r["accession"]
        assert r["scope"]=="Danish environmental soil Nitrosotalea genome"
        path=refs/r["name"]
        assert sha256(path.read_bytes()).hexdigest()==r["sha256"]
        raw=gzip.decompress(path.read_bytes());seq=records(raw)
        ncbi=ncbi_stats(refs/(acc+"_stats.txt"))
        assert "1.2.9" in ncbi["method"] and ncbi["tech"]=="Illumina"
        stats=measures(seq)
        for a,b in [("contig-count","contigs"),("total-length","total_bases"),("contig-N50","n50")]:assert ncbi[a]==stats[b]
        labels=[];barcodes=set()
        for h,s in seq:
            m=re.search(rb" isolate (MFD\d+)_ilm_asm_bin\d+ (k127_\d+),",h)
            assert m and b"Nitrosotalea sp." in h and len(s)>=1000
            barcodes.add(m[1].decode());labels.append(m[2].decode());all_ids[h.split()[0].decode()]+=1
        assert len(set(labels))==len(seq) and len(barcodes)==1
        numbers.update(labels)
        barcode,=barcodes
        sm=samples[barcode]
        assert sm["mfd_sampletype"].lower()=="soil" and sm["Metagenome_assembly"]==barcode+".fa"
        row=dict(accession=acc,sample=barcode,source_assembly=sm["Metagenome_assembly"],ncbi_reported_method=ncbi["method"],
                 ncbi_reported_technology=ncbi["tech"],all_k127_labels_verified=len(labels),deposited_MAG_metrics=stats,checks=[])
        for key,threshold in [("study",1000),("sensitivity_ncbi_N50",ncbi["contig-N50"])]:
            dest=work/(acc+"-"+key)
            inputs=work/(acc+"-list.txt");inputs.write_text(str(path.resolve())+"\n")
            actual=subprocess.run([str(core),"filterbylen",str(threshold)],input=raw,capture_output=True,check=True)
            run(["java","-jar",jar,"megahit","filter-contigs","--release","1.2.9","--inputs",inputs,"--min-contig-len",threshold,"--out",dest])
            original=actual.stdout
            filtered=[(h,s) for h,s in seq if len(s)>=threshold]
            assert records(original)==filtered and (dest/"final.contigs.fa").read_bytes()==original
            metrics=measures(filtered)
            with (dest/"contig-stats.tsv").open() as f:java,=list(csv.DictReader(f,delimiter="\t"))
            for k,value in metrics.items():
                expected=metrics["total_bases"]//metrics["contigs"] if k=="mean_length" else value
                assert int(java[k])==expected,(k,java[k],expected)
            assert actual.stderr.decode().strip()==(dest/"contig-stats.txt").read_text().strip()
            row["checks"].append(dict(mode=key,minimum_length=threshold,reference_and_native_fasta_bytes_identical=True,
                                      source_text_statistics_exact=True,reference_statistics_compared=6,
                                      retained=metrics["contigs"],retained_bp=metrics["total_bases"],sha256=sha256(original).hexdigest()))
        result.append(row)
    assert len(result)==10 and all(v==1 for v in all_ids.values())
    return dict(published_roster=sample_roster,postbinning_genomes=result,
                distinct_genbank_contigs=len(all_ids),original_k127_labels=sum(numbers.values()),distinct_k127_labels_across_samples=len(numbers),
                bases=sum(r["deposited_MAG_metrics"]["total_bases"] for r in result),source_stat_fields=len(result)*3,
                direct_vs_native_runs=len(result)*2,historical_unbinned_assembly_recreated=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["jar","core","refs","manifest","work","out"]:p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args();a.work.mkdir(exist_ok=False,parents=True)
    manifest=json.loads(a.manifest.read_bytes())
    result=dict(status="PASS",jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),original_binary_sha256=sha256(a.core.read_bytes()).hexdigest(),
                P037=source_table(a.refs/"P037-supplement-tables1-5.xlsx"),P054=compare(a.jar,a.core,a.refs,manifest,a.work))
    a.out.write_text(json.dumps(result,indent=2)+"\n")
