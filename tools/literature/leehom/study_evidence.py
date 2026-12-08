"""Summarize authenticated public study records, source signatures, residual controls and consensus ties."""
import argparse,collections,hashlib,json,shlex
from pathlib import Path
from study_replay import fq,result_fastq,result_bam
def hash_id(x):return hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()
def audit(root):
    q={pid:[json.loads(f.read_bytes()) for f in sorted((root/"prefixes"/pid).glob("*.json"))] for pid in ["P025","P071"]}
    st=collections.Counter();versions=collections.Counter();profiles=collections.Counter();flags=[];other=[]
    for r in q["P071"]:
        programs=[dict(x.split(":",1) for x in s.split("\t")[1:] if ":" in x) for s in r["program_lines"]]
        direct=[v for v in programs if v.get("PN","").lower()=="leehom"]
        st["direct_BAMs"]+=bool(direct);st["legacy_BAMs"]+=not direct
        if not direct:
            assert any("mergetrimreads" in p.get("PN","").lower() for p in programs);other.append(r["run"])
        for v in direct:
            cmd=shlex.split(v["CL"]);versions[v["VN"]]+=1
            flags.extend([cmd[cmd.index("-c")+1].count(",")+1]);profiles["allowMissing" if "--allowMissing" in cmd else "no_allowMissing"]+=1
            assert "--ancientdna" in cmd and "-f" in cmd and "-s" in cmd
        st["mapped_dictionary"]+=bool(r["reference_dictionary"]);st["unmapped_dictionary"]+=not r["reference_dictionary"]
        st["with_complete_mate_names"]+=r["complete_mate_names"]>0
    observed=json.loads((root/"publication/STUDY-REPLAY.json").read_bytes())["records"]
    cmp=[];comp=bytes.maketrans(b"ACGTN",b"TGCAN")
    for paper,profile in [("P025","paper-default"),("P025","ancient"),("P071","reported-command")]:
        members=[v for v in observed if v["status"]=="PASS" and (v["paper"],v["profile"])==(paper,profile)]
        ties=0
        for v in members:
            base=root/"controls"/paper/v["run"];dest=root/"runs"/paper/v["run"]/profile;fast,_=result_fastq(dest/"fastq");bam=result_bam(dest/"bam")
            inps=[{i:(s,q) for i,s,q in fq(base/f"R{j}.fastq")} for j in (1,2)]
            assert v["matching_output_channel_names"] and v["quality_differences"]==0 and v["differing_lengths"]==0
            for (i,k),(s,quality) in fast.items():
                t,_=bam[(i,k)]
                for j,(a,b) in enumerate(zip(s,t)):
                    if a==b:continue
                    pos=len(s)-j-1;u,p=inps[0][i];v2,q2=inps[1][i]
                    assert k=="merged" and j<len(u) and 0<=pos<len(v2) and p[j]==q2[pos] and {a,b}=={u[j],v2.translate(comp)[pos]}
                    ties+=1
        cmp.append(dict(paper=paper,profile=profile,libraries=len(members),pairs=sum(v["pairs"] for v in members),
             merged=sum(v["channels"]["merged"] for v in members),retained_as_pairs=sum(v["channels"]["r1"] for v in members),
             merged_ge30=sum(v["merged_retained_ge30"] for v in members),equal_quality_conflicting_consensus_calls=ties,
             channel_membership_and_phred_agree=True))
    full=json.loads((root/"publication/STUDY-WHOLE.json").read_bytes())
    mapped=[r for r in full["complete_archives"] if r["paper"]=="P025"]
    ena=json.loads((root/"p025-ena.json").read_bytes());fastqs=collections.Counter(len(r["fastq_ftp"].split(";")) if r["fastq_ftp"] else 0 for r in ena)
    return dict(status="PASS",P025=dict(ENA_runs=len(ena),all_submitted_BAM_BAI=sum(r["submitted_format"]=="BAM;BAI" for r in ena),ENA_single_fastq=fastqs[1],ENA_three_fastqs=fastqs[3],ENA_no_fastq=fastqs[0],
        inspected_primary_BAMs=len(q["P025"]),control_runs_with_eligible_pairs=7,complete_screening_BAMs=len(mapped),matched_published_unique_counts=sum(r["counts"]["records"]==r["source_table_unique_ge30_mq25"] for r in mapped)),
        P071=dict(archive_inventory=396,all_attempted=396,readable=len(q["P071"]),unavailable=396-len(q["P071"]),counts=dict(st),direct_program_versions=dict(versions),
        header_options=dict(profiles),chimera_counts=sorted(set(flags)),legacy_run_accessions=other,
        retained_control_scope="Processed unmapped BAMs preserve original residual paired sequences and merged singletons. The original mates underlying merged singletons cannot be reconstructed from those outputs."),
        historical_comparisons=cmp,source_prefix_inventory_sha256={pid:hash_id({v["run"]:v["source"]["sha256"] for v in rows}) for pid,rows in q.items()},
        original_BAM_vs_FASTQ_check="Every channel-member and Phred score agreed. Every observed discordant consensus base was one of the two equally scored conflicting mate bases.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path);a=p.parse_args();r=audit(a.root)
    with a.out.open("x") as o:json.dump(r,o,indent=2);o.write("\n")
