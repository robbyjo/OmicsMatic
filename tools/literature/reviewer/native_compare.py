"""Compare packaged REViewer operations on every tagged human example and its frozen pileup."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def plot_truth(path):
    root=ET.parse(path).getroot()
    tag="{http://www.w3.org/2000/svg}"
    rectangles=root.findall(tag+"rect")
    glyphs=root.findall(tag+"text")
    arrows=[e for e in root.findall(tag+"line") if e.get("marker-end")=="url(#arrow)"]
    starts=[int(e.get("d").split()[2]) for e in root.findall(tag+"path")
            if re.match(r"M 10 [0-9]+ h [0-9]+ v 18 ",e.get("d",""))]
    assert starts==sorted(set(starts)) and len(starts) in (1,2)
    out=[]
    for idx,y in enumerate(starts):
        next_y=starts[idx+1] if idx+1<len(starts) else float("inf")
        for arrow in arrows:
            if int(arrow.get("y1"))+11!=y:
                continue
            left,right=(int(arrow.get(a)) for a in ("x1","x2"))
            path_units=[r for r in rectangles if int(r.get("y"))==y and left<=int(r.get("x"))<right]
            label=next(t.text for t in glyphs if int(t.get("y"))==y-11 and int(t.get("x"))==(left+right)//2)
            copies=int(label.split()[0])
            assert len(path_units)==copies
            width=int(path_units[0].get("width"))
            motif="".join(t.text for t in glyphs if int(t.get("y"))==y+9 and left<=int(t.get("x"))<left+width)
            color={"url(#OrangeWhiteOrange)":"#fc8d62","url(#GreenWhiteGreen)":"#66c2a5"}[path_units[0].get("fill")]
            lengths=Counter()
            for r in rectangles:
                if not (y<int(r.get("y"))<next_y) or r.get("height")!="10":continue
                x=int(r.get("x")); end=x+int(r.get("width"))
                overlap=max(0,min(end,right)-max(x,left))//10
                if r.get("fill")==color:
                    lengths["ambiguous" if float(r.get("opacity"))<1 else "unique"]+=overlap
                elif r.get("fill")=="#cdcdcd":
                    lengths["gray"]+=overlap
            out.append((idx+1,motif,copies,(right-left)//10,lengths["unique"],lengths["ambiguous"],lengths["gray"]))
    return out

def graph_truth(bam,locus):
    raw=subprocess.check_output(["samtools","view",bam],text=True)
    totals=defaultdict(Counter);matches=0
    for record in raw.splitlines():
        fields=record.split("\t")
        value=next(x[5:] for x in fields[11:] if x.startswith("XG:Z:"))
        ident,offset,alignment=value.split(",")
        if ident!=locus:continue
        matches+=1;seen=set(); consumed=0
        for node,operations in re.findall(r"(\d+)\[([^\]]+)\]",alignment):
            c=totals[int(node)];c["visits"]+=1
            if node not in seen:
                c["reads"]+=1;seen.add(node)
            for n,op in re.findall(r"(\d+)([MXDIS])",operations):
                count=int(n);c[op]+=count
                if op!="D":consumed+=count
                if op!="M":c["events"]+=1
        assert consumed==len(fields[9])
    return totals,matches

def main():
    p=argparse.ArgumentParser()
    for name in ("source","renders","jar","out"):
        p.add_argument(name,type=Path)
    args=p.parse_args();args.out.mkdir()
    tests=args.source/"reviewer/tests"
    results=[]
    def run(op,key,input_path,out,*extra):
        subprocess.run(["java","-jar",args.jar,"reviewer",op,"--"+key,input_path,"--out",out,*extra],check=True,stdout=subprocess.DEVNULL)
    for bam in sorted((tests/"inputs/bamlets").glob("*.bam")):
        ident=bam.stem; locus,sample=ident.split("_")
        original=args.renders/(ident+"."+locus+".svg")
        frozen=tests/"frozen_outputs/images"/original.name
        summaries=[]
        for label,svg in (("regenerated",original),("frozen",frozen)):
            dest=args.out/(ident+"-"+label)
            run("pileup-summary","svg",svg,dest)
            truth=plot_truth(svg)
            rows=table(dest/"alleles.tsv")
            extracted=[(int(r["haplotype"]),r["motif"],int(r["copies"]),int(r["repeat_bp"]),int(r["unique_match_bases"]),
                int(r["ambiguous_match_bases"]),int(r["gray_bases"])) for r in rows]
            assert extracted==truth and all(abs(float(r["matched_depth"])-(u+a)/bp)<1e-12 for r,(_,_,_,bp,u,a,_) in zip(rows,truth))
            for r in table(dest/"positions.tsv"):
                assert int(r["gray_bases"])==sum(int(r["gray_"+c]) for c in ("A","C","G","T","other"))
            summaries.append(rows)
        a,b=summaries
        metric=table(args.renders/(ident+".metrics.tsv"))
        assert len(metric)==1 and metric[0]["VariantId"]==locus
        lengths=list(map(int,metric[0]["Genotype"].split("/")))
        depth=list(map(float,metric[0]["AlleleDepth"].split("/")))
        assert lengths==[int(r["copies"]) for r in a] and len(depth)==len(a)
        dest=args.out/(ident+"-graph");run("graph-evidence","reads",bam,dest,"--locus",locus)
        truth,nreads=graph_truth(bam,locus);nodes=table(dest/"nodes.tsv")
        assert len(truth)==len(nodes)
        for r in nodes:
            c=truth[int(r["node"])]
            assert [int(r[k]) for k in ("reads","visits","matched_bases","mismatched_bases","inserted_bases","deleted_bases","softclipped_bases")]==[c[k] for k in ("reads","visits","M","X","I","D","S")]
        events=len(table(dest/"events.tsv"));assert events==sum(c["events"] for c in truth.values())
        by_size=lambda rows:sorted((r["motif"],int(r["copies"]),float(r["matched_depth"])) for r in rows)
        old,new=by_size(b),by_size(a)
        results.append(dict(locus=locus,original_svg=digest(original),frozen_svg=digest(frozen),alleles=len(a),
            copies_agree_frozen=[r["copies"] for r in a]==[r["copies"] for r in b],
            depth_delta=[abs(float(r["matched_depth"])-d) for r,d in zip(a,depth)],
            unordered_genotype_agrees=[v[:2] for v in old]==[v[:2] for v in new],
            matched_allele_depth_changes=[abs(i[2]-j[2]) for i,j in zip(old,new) if i[:2]==j[:2]],
            depth_change_frozen=[abs(float(r["matched_depth"])-float(s["matched_depth"])) for r,s in zip(a,b)],
            reads=nreads,nodes=len(nodes),events=events))
    assert len(results)==13
    differences=[d for r in results for d in r["depth_delta"]]
    changes=[d for r in results for d in r["depth_change_frozen"]]
    report=dict(status="PASS",jar_sha256=digest(args.jar),source_commit="7cd3be55cd67566d23d9272600e484edc72edbf8",cases=13,
        pileups=26,alleles_per_set=sum(r["alleles"] for r in results),all_geometry_and_match_counts_agree_with_independent_reader=True,
        original_metric_copy_agreements=len(differences),original_depth_agrees_at_reported_precision=sum(d<=.005000001 for d in differences),
        max_abs_depth_delta=max(differences),frozen_svg_byte_matches=sum(r["original_svg"]==r["frozen_svg"] for r in results),
        frozen_copy_concordant_cases=sum(r["copies_agree_frozen"] for r in results),max_frozen_vs_regenerated_depth_change=max(changes),
        frozen_unordered_genotype_concordant=sum(r["unordered_genotype_agrees"] for r in results),
        max_frozen_vs_regenerated_depth_change_matched_by_motif_and_length=max(d for r in results for d in r["matched_allele_depth_changes"]),
        samtools_checked_alignments=sum(r["reads"] for r in results),samtools_checked_node_rows=sum(r["nodes"] for r in results),
        checked_nonmatch_events=sum(r["events"] for r in results))
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    (args.out/"case-results.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(report))

if __name__=="__main__":
    main()
