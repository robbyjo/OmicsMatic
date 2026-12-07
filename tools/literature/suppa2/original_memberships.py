"""Compare source-generated memberships plus both releases' scientific outputs with deposited annotations."""
import argparse,json
from collections import Counter
from pathlib import Path
def events(paths):
    events={}
    for path in paths:
        with path.open() as f:
            assert next(f).rstrip()=="seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts"
            for line in f:
                chrom,gene,key,inc,all_tx=line.rstrip().split("\t")
                assert key not in events
                events[key]=(chrom,gene,frozenset(inc.split(",")),frozenset(all_tx.split(",")))
    return events
def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);a=ap.parse_args();r=a.root.resolve()
    deposit=events([r/"inputs/chr11.ioe"]);out={}
    for v in ("2.3","2.4"):
        for strat in ("strict","variable"):
            actual=events((r/"direct"/v/strat).glob("*.ioe"));both=actual.keys()&deposit.keys()
            eq=sum(actual[k]==deposit[k] for k in both)
            if strat=="strict":assert eq==len(actual)==len(deposit)
            counts=Counter(k.split(";")[1].split(":")[0] for k in actual)
            out[v+"_"+strat]=dict(generated=len(actual),deposited=len(deposit),shared_event_ids=len(both),
                same_key_and_memberships=eq,original_event_counts=dict(sorted(counts.items())),
                strand_counts=dict(Counter(k.rsplit(":",1)[1] for k in actual)))
    (r/"ORIGINAL-MEMBERSHIPS.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":main()
