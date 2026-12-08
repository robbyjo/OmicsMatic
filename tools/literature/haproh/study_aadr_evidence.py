"""Compare later public Ranis/ancient callsets with the original published figure classes and bands."""
import argparse,json
from pathlib import Path
from study_figures import filtered
from study_published import figure76,record_ranis,source_summaries
from study_graphics import ranis

def run(root):
    bars=figure76(root);tracks=ranis(root)
    meta=json.loads((root/"targets/P025-AADR/participants.json").read_bytes());entries=[]
    for who,r in meta.items():
        name=r["label"]
        if "constituent" in name:continue
        source=source_summaries(root,"P025-AADR",who)
        entry=record_ranis(source,name,bars);entry["original_AADR_covered_autosomal"]=r["called_autosomal"]
        if name in tracks:
            track=tracks[name]["per_autosome"];matches={}
            for density in [0,50,100]:
                t=filtered(root,"P025-AADR",who,density);calls=[int(sum(t.ch==i)) for i in range(1,23)]
                matches[str(density)]=dict(matching_chromosome_segment_counts=sum(a==b for a,b in zip(calls,track)),computed_calls=sum(calls),visible_figure_bands=sum(track))
            entry["fig7_7_counts"]=matches
        entries.append(entry)
    assert len(entries)==11
    summary={}
    for density in ["0","50","100"]:
        x=[r["comparison"][density] for r in entries]
        track=[r["fig7_7_counts"][density] for r in entries if "fig7_7_counts" in r]
        summary[density]=dict(within_2cm_of_printed_figure_bins=sum(v["within_2cm"] for v in x),figure_bins_compared=len(x)*4,max_abs_bin_cm=max(v["max_abs_bin_cm"] for v in x),matching_chromosome_counts=sum(v["matching_chromosome_segment_counts"] for v in track),chromosome_counts_compared=len(track)*22)
    return dict(status="PASS",participants=len(entries),whole_autosomal_runs=22*len(entries),paper="P025",source="AADR v66.p1 (later public callsets)",results=entries,aggregate=summary,scope="Twelve original observed bar groups include pooled damage-filtered Ranis12. Eleven named targets were available as later-released genotypes. Figure 7.7 omits Oase1. Digitization measures displayed lengths and bands; its resolution limits breakpoint precision.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();s=run(a.root)
    with a.out.open("x") as f:json.dump(s,f,indent=2);f.write("\n")
