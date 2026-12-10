"""Compare all mapped fields, every failed lookup, cross-study positions and reference alleles."""
import argparse
import collections
import csv
import hashlib
import json
import mmap
from pathlib import Path

def rows(file):
    with file.open() as f:
        yield from csv.DictReader(f,delimiter="\t")

def digest(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def compare_engines(root):
    cases={}
    for name in ("points","allele-spans"):
        ref=root/(name+"-direct162")
        counts=collections.Counter(int(r["mappings"]) for r in rows(ref/"counts.tsv"))
        directions=collections.Counter(r["strand"] for r in rows(ref/"ranges.tsv"))
        files={}
        for filename in ("counts.tsv","ranges.tsv"):
            reference=digest(ref/filename)
            result={x:digest(root/(name+"-"+x)/filename) for x in ("direct162","direct172","packaged162","packaged172","native")}
            if set(result.values())!={reference}:
                raise ValueError("Ordered source byte discrepancy: "+str(result))
            files[filename]=result
        cases[name]={"inputs":sum(counts.values()),"hits":sum(k*v for k,v in counts.items()),"unmapped":counts[0],"single_hit":counts[1],"multiple_hit":sum(v for k,v in counts.items() if k>1),
                     "inputs_by_number_of_mapping_blocks":dict(sorted(counts.items())),"strand_of_hits":directions,
                     "all_ordered_fields_and_all_zero_hit_inputs_exact":True,"output_sha256":files}
    return cases

def source_hits(file):
    result=collections.defaultdict(list)
    for r in rows(file):
        result[r["id"]].append((r["chrom"],int(r["start"]),int(r["end"]),r["strand"]))
    return result

def allele_counts(stage,points,spans):
    fai={}
    for s in (stage/"raw/GRCh38.fa.fai").read_text().splitlines():
        chrom,size,offset,cols,width=s.split("\t")[:5]
        fai[chrom]=(int(size),int(offset),int(cols),int(width))
    complement=str.maketrans("ACGT","TGCA")
    counts=collections.defaultdict(collections.Counter)
    association_records=collections.Counter()
    by_rs=collections.defaultdict(set)
    mapped_by_rs=collections.defaultdict(set)
    source_by_rs=collections.defaultdict(set)
    hit_classes=collections.defaultdict(set)
    with (stage/"raw/GRCh38.fa").open("rb") as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as seq:
        def lookup(ch,lo,hi):
            if ch not in fai: return None
            size,offset,cols,width=fai[ch]
            if not 1 <= lo <= hi <= size: return None
            pos=lambda b: offset+((b-1)//cols)*width+(b-1)%cols
            return seq[pos(lo):pos(hi)+1].replace(b"\n",b"").replace(b"\r",b"").decode().upper()
        for r in rows(stage/"panel/crosswalk.tsv"):
            ref,alt=r["ref_allele"],r["alt_allele"]
            tag="SNV" if len(ref)==len(alt)==1 else "non_SNV"
            rs=r["rsid"]
            source=(r["chrom"],int(r["pos"]))
            anchor=points.get(r["id"],[])
            source_by_rs[rs].add(source)
            by_rs[rs].add(tag)
            hit_classes[rs].add(len(anchor))
            for chrom,lo,hi,orient in anchor:
                mapped_by_rs[rs].add((chrom,lo,hi))
            if r["chrom"]=="chr22": association_records["chr22_source_allele_records"]+=1
            for cell in ("mono","neut","tcel"):
                association_records[cell+"_selected_associations"]+=int(r[cell+"_rows"])
            if set(ref+alt)-set("ACGT"):
                counts[tag]["ambiguous_or_symbolic_source_bases"]+=1
                continue
            hits=anchor if tag=="SNV" else spans.get(r["id"]+"_"+str(int(r["pos"])+len(ref)-1),[])
            if len(hits)!=1:
                counts[tag]["multiple_or_split" if hits else "unmapped"]+=1
                continue
            ch,lo,hi,strand=hits[0]
            if hi-lo+1!=len(ref):
                counts[tag]["incomplete_reference_span"]+=1
                continue
            flip=strand=="-"
            reference=ref.translate(complement)[::-1] if flip else ref
            alternate=alt.translate(complement)[::-1] if flip else alt
            genome=lookup(ch,lo,hi)
            outcome=("unavailable" if genome is None else "REF_match" if genome==reference else "ALT_match" if genome==alternate else "neither_matches")
            counts[tag][("reverse_" if flip else "forward_")+outcome]+=1
    return counts,association_records,by_rs,mapped_by_rs,source_by_rs,hit_classes

def cross_targets(stage,sources):
    by_rs,mapped,source,hit_classes=sources
    tables={"S4":collections.defaultdict(set),"S5":collections.defaultdict(set),"union":collections.defaultdict(set)}
    s7=collections.defaultdict(set)
    for r in rows(stage/"panel/target.tsv"):
        key=r["rsid"]
        locus=(r["chrom"],int(r["start"]),int(r["end"]))
        tables[r["table"]][key].add(locus)
        tables["union"][key].add(locus)
        if r["in_S7"]=="1":
            s7[key].add(locus)
    tables["S7_positions_with_S4_or_S5_rsid"]=s7
    out={}
    for table,targets in tables.items():
        c=collections.Counter()
        examples=collections.defaultdict(list)
        for rs,destinations in targets.items():
            c["target_rsids"]+=1
            if rs not in source:
                c["not_observed_in_BLUEPRINT"]+=1
                continue
            c["observed_in_BLUEPRINT"]+=1
            c["records_with_multiple_target_loci"]+=len(destinations)>1
            c["records_with_multiple_source_loci"]+=len(source[rs])>1
            if len(source[rs])>1 or len(destinations)>1:
                status="ambiguous_source_or_target_position"
            elif not mapped[rs]:
                status="unmapped"
            elif hit_classes[rs]!={1}:
                status="multiple_chain_hits"
            elif mapped[rs]==destinations:
                status="exact_target_position"
            else:
                status="discordant_target_position"
                c["discordant_containing_non_SNV"]+="non_SNV" in by_rs[rs]
                target=next(iter(destinations))
                lifted=next(iter(mapped[rs]))
                c["discordant_same_chromosome"]+=target[0]==lifted[0]
                c["discordant_one_base_on_same_chromosome"]+=target[0]==lifted[0] and abs(target[1]-lifted[1])==1
                c["discordant_source_coordinates_match_as_if_unlifted"]+=any((ch,lo,lo) in destinations for ch,lo in source[rs])
            c[status]+=1
            if status!="exact_target_position" and len(examples[status])<4:
                examples[status].append({"rsid":rs,"hg19_source":sorted(source[rs]),"mapped_hg38":sorted(mapped[rs]),"published_hg38":sorted(destinations)})
        assert c["observed_in_BLUEPRINT"]==sum(c[k] for k in ("exact_target_position","unmapped","multiple_chain_hits","discordant_target_position","ambiguous_source_or_target_position"))
        for status in ("not_observed_in_BLUEPRINT","ambiguous_source_or_target_position","unmapped","multiple_chain_hits","exact_target_position","discordant_target_position"):
            c.setdefault(status,0)
        out[table]={"counts":dict(c),"first_examples":dict(examples)}
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",type=Path,required=True)
    ap.add_argument("--qualified",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    comparisons=compare_engines(a.qualified)
    points=source_hits(a.qualified/"points-direct162/ranges.tsv")
    spans=source_hits(a.qualified/"allele-spans-direct162/ranges.tsv")
    allele,counts,*source=allele_counts(a.stage,points,spans)
    checks=cross_targets(a.stage,source)
    record={"status":"PASS","jar_sha256":json.loads((a.qualified/"run.json").read_text())["jar_sha256"],
            "rtracklayer_versions":["1.62.0","1.72.0"],"paper_workflow_version":"1.26.0",
            "cases":comparisons,"association_counts":counts,"GRCh38_reference_allele_check":allele,
            "coordinate_crosscheck":checks,"tolerance":"Exact chromosome and both integer endpoints, with ordered hit rank and multiplicity retained. Discordance with public external coordinates is reported and does not determine engine qualification."}
    a.out.write_text(json.dumps(record,indent=2)+"\n")

if __name__=="__main__":
    main()
