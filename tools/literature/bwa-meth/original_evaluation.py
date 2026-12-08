"""Compare independent GEM coordinates, published tutorial counts and original FASTQ sequence and quality."""
import collections,csv,gzip,json,sys
from pathlib import Path
from original_direct import READS
def main(work):
    raw=json.loads((work/"ORIGINAL-DIRECT.json").read_text())["cases"]["tutorial-paired"]["flags"]
    expected={"records":92791,"mapped":92723,"proper":92276};actual={k:raw[k] for k in expected}
    refs={r["query"]:r for r in csv.DictReader((work/"human/locus/deposited.tsv").open(),delimiter="\t")}
    names=set();bins=collections.Counter()
    for line in (work/"direct/published-GEM-locus/alignment.sam").open():
        if line.startswith("@"):continue
        r=line.rstrip("\n").split("\t");flag=int(r[1]);q=r[0]
        if flag&(256|2048):continue
        assert q in refs and q not in names;names.add(q)
        if flag&4:bins["unmapped"]+=1;continue
        prior=refs[q];rev=bool(flag&16)==bool(int(prior["reverse"]));offset=abs(int(r[3])-int(prior["pos"]))
        bins["mapped"]+=1
        if r[2]==prior["chr"] and rev:
            bins["same_chromosome_and_strand"]+=1
            if offset<=10:bins["within_10_bp_same_strand"]+=1
            if offset==0:
                bins["exact_start_and_strand"]+=1
                if r[5]==prior["cigar"]:bins["exact_start_strand_and_cigar"]+=1
        if int(r[4])>=30:
            bins["upstream_MAPQ_ge_30"]+=1
            if rev and offset==0 and r[2]==prior["chr"]:bins["upstream_MAPQ_ge_30_exact_start_and_strand"]+=1
    assert names==set(refs) and len(names)==512
    integrity={}
    for name,read in (("human-paired","human-pair"),("tutorial-paired","tutorial-pair"),("published-GEM-locus","locus-single")):
        lookup={}
        for i,p in enumerate(READS[read]):
            with gzip.open(work/p,"rt") as inp:
                for h in inp:
                    seq=next(inp).strip();next(inp);qual=next(inp).strip();key=h.split()[0][1:]
                    if key.endswith(("/1","/2")):key=key[:-2]
                    lookup[key,i+1]=(seq,qual)
        checked=matched=quality_matched=high=missing=hard=unmapped_reverse=unoriented_source=0
        for l in (work/"direct"/name/"alignment.sam").open():
            if l.startswith("@"):continue
            r=l.rstrip("\n").split("\t");flags=int(r[1])
            if flags&(256|2048):continue
            num=2 if flags&128 else 1;seq,qual=lookup[r[0],num]
            as_sequenced=seq
            if flags&16:seq=seq.translate(str.maketrans("ATGCN","TACGN"))[::-1];qual=qual[::-1]
            if "H" in r[5]:hard+=1;continue
            if r[9]=="*" or r[10]=="*":missing+=1;continue
            if flags&4 and flags&16:
                unmapped_reverse+=1
                unoriented_source+=(r[9].upper()==as_sequenced.upper() and seq.upper()!=r[9].upper())
            checked+=1;matched+=(seq.upper()==r[9].upper());quality_matched+=(qual==r[10])
            if int(r[4])>=30 and not flags&(4|512):high+=1
        integrity[name]={"primary_without_hard_clip_or_missing_fields":checked,"original_sequence_restored":matched,"quality_in_correct_orientation":quality_matched,"qc_pass_mapped_MAPQ_ge_30":high,"unmapped_reverse_records":unmapped_reverse,"unmapped_reverse_original_orientation_instead_of_flag_orientation":unoriented_source,"hard_clipped":hard,"missing_read_fields":missing}
        assert matched+unoriented_source==quality_matched==checked,(name,integrity[name])
    result={"status":"PASS","tutorial":{"published_in_example_readme":expected,"observed_with_locked_0_2_2_BWA_0_7_17":actual,"observed_minus_documented":{k:actual[k]-v for k,v in expected.items()},"assessment":"The release README reports a different flagstat snapshot. Its BWA version and generating environment are unspecified. The independent direct run using the study lock is the adapter comparator."},
            "GEM_comparison":{"source":"ENCFF205TUV","input_queries":len(names),"counts":dict(bins),"scope":"Selected by confidence in the deposited GEM alignment; BWA-meth aligned within the first 300 kb of chromosome 1. An exact location requires the same reference start, strand and chromosome."},
            "source_orientation_warning":"For unmapped alignments with 0x10, v0.2.2 writes the as-sequenced bases while retaining the reverse flag and already reoriented QUAL. Use original FASTQ to recover those reads.", "original_read_and_base_quality_recovery":integrity}
    (work/"ORIGINAL-INDEPENDENT.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
