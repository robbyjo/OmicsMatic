"""Compare a fresh two-chain human JAG1–NOTCH2 prediction to the experimental rat homolog 5UK5."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1
import numpy as np
from scipy.spatial.distance import cdist

from study_models import model, native

DOMAINS = [("JAG1","P78504",34,334,"B"),("NOTCH2","Q04721",298,492,"A")]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def predicted_ca(pdb):
    coords = {}
    for line in pdb.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM  ") or line[12:16].strip()!="CA" or line[16] not in (" ","A"):
            continue
        if line[26]!=" ":
            raise ValueError("The prediction contains an insertion code")
        chain = coords.setdefault(line[21],{})
        pos = int(line[22:26])
        assert pos not in chain
        chain[pos]=(seq1(line[17:20]), [float(line[i:i+8]) for i in (30,38,46)])
    return coords


def correspondence(refs, pred, rat):
    aligner=Align.PairwiseAligner(mode="global")
    aligner.substitution_matrix=substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score=-10
    aligner.extend_gap_score=-0.5
    rows=[]
    summary=[]
    for gene,uniprot,start,end,target in DOMAINS:
        seq="".join((refs/(uniprot+".fasta")).read_text().splitlines()[1:])[start-1:end]
        matches=[(ch,list(positions)) for ch,positions in pred.items() if "".join(v[0] for v in positions.values())==seq]
        if len(matches)!=1:
            raise ValueError(f"{gene} lacks an unambiguous exact complete predicted chain")
        chain,positions=matches[0]
        aln=aligner.align(seq,rat["sequences"][target])[0]
        pairs=[]
        for i,j in aln.indices.T:
            other=rat["auth"].get((target,int(j)+1))
            if i<0 or j<0 or other is None:
                continue
            site=rat["sites"][target,other]
            ident=seq[i]==seq1(site[1])
            pairs.append(dict(gene=gene,identifier=uniprot,precursor_position=start+int(i),
                              chain1=chain,residue1=positions[i],chain2=target,residue2=other,
                              equivalent_amino_acid=ident))
        summary.append(dict(gene=gene,human_range=[start,end],predicted_chain=chain,
                            rat_chain=target,rat_protein=("JAG1" if target=="B" else "NOTCH1"),
                            query_residues=len(seq),observed_pairs=len(pairs),identical_parent_residues=sum(x["equivalent_amino_acid"] for x in pairs)))
        rows.extend(pairs)
    return rows,summary


def run(refs,pdb,scores,a3m,java,out,producer):
    out.mkdir(parents=True,exist_ok=False)
    rat=model(refs,"5UK5")
    pred=predicted_ca(pdb)
    assert len(pred)==2
    mapped,summary=correspondence(refs,pred,rat)
    output=[]
    arrays={}
    for label,selected,fit_gene in [("ligand_only",["JAG1"],"JAG1"),
             ("receptor_only",["NOTCH2"],"NOTCH2"),("ligand_fit_receptor_held_out",["JAG1","NOTCH2"],"JAG1")]:
        rows=[r for r in mapped if r["gene"] in selected]
        path=out/(label+".tsv")
        cols=["id","chain1","residue1","chain2","residue2","use_for_fit","precursor_position","gene"]
        with path.open("w", newline="") as file:
            w=csv.DictWriter(file,fieldnames=cols,delimiter="\t",lineterminator="\n",extrasaction="ignore")
            w.writeheader()
            for idx,r in enumerate(rows,1):
                w.writerow(dict(r,id=idx,use_for_fit=int(r["gene"]==fit_gene)))
        a=np.array([pred[r["chain1"]][r["residue1"]][1] for r in rows])
        b=np.array([rat["sites"][r["chain2"],r["residue2"]][0] for r in rows])
        use=np.array([r["gene"]==fit_gene for r in rows])
        ac,bc=a[use].mean(axis=0),b[use].mean(axis=0)
        u,_,vt=np.linalg.svd((a[use]-ac).T@(b[use]-bc))
        rot=u@np.diag([1.,1.,np.sign(np.linalg.det(u@vt))])@vt
        err=np.linalg.norm((a-ac)@rot+bc-b,axis=1)
        folder=out/label
        native(java,"compare-structures",["--model",pdb,"--reference",refs/"5UK5.cif","--pairs",path],folder)
        with next(folder.rglob("residuals.tsv")).open() as file:
            observed=list(csv.DictReader(file,delimiter="\t"))
        assert len(observed)==len(err) and all(x["id"]==str(i) for i,x in enumerate(observed,1))
        worst=float(max(abs(float(x["residual_angstrom"])-v) for x,v in zip(observed,err)))
        assert worst<0.00002
        output.append(dict(case=label,fit_residues=int(use.sum()),fit_rmsd_angstrom=float(np.sqrt(np.mean(err[use]**2))),
                           held_out_residues=int((~use).sum()),held_out_rmsd_angstrom=float(np.sqrt(np.mean(err[~use]**2))) if (~use).any() else None,
                           all_residual_rows=len(err),native_vs_numpy_max_error_angstrom=worst))
        if len(selected)==1:
            arrays[fit_gene]=(a,b)
    # Descriptive Cα contact agreement uses the two intact deposited poses before any independent per-chain fit.
    comparable=[]
    for i in (0,1):
        comparable.append(cdist(arrays["JAG1"][i],arrays["NOTCH2"][i])<=8.)
    pp,rr=comparable
    metrics=json.loads(scores.read_bytes())
    cfg=json.loads((pdb.parent/"config.json").read_bytes())
    status=json.loads((pdb.parent/"analysis-status.json").read_bytes())
    assert status["exit_code"]==0 and status["status"] in ("completed","completed-with-warnings")
    assert 0<=metrics["ptm"]<=1 and 0<=metrics["iptm"]<=1 and len(metrics["plddt"])==496
    assert len(metrics["pae"])==496 and all(len(row)==496 for row in metrics["pae"])
    with a3m.open() as source:
        input_header=source.readline().strip()
        query_header=source.readline()
        assert query_header.startswith(">")
        query=[]
        sequence_records=1
        in_query=True
        for line in source:
            if line.startswith(">"):
                sequence_records+=1
                in_query=False
            elif in_query:
                query.append(line.strip())
    assert input_header.startswith("#301,195")
    query_sequence="".join(query)
    generated_sequence="".join("".join(v[0] for v in pred[r["predicted_chain"]].values()) for r in summary)
    assert query_sequence==generated_sequence
    return dict(status="PASS",coordinate_jar_sha256=digest(java),prediction_jar_sha256=producer,
                input_a3m_sha256=digest(a3m),predicted_pdb_sha256=digest(pdb),model_scores_sha256=digest(scores),
                experimental_reference_sha256=digest(refs/"5UK5.cif"),dimensions=summary,
                fresh_confidence=dict(ptm=metrics["ptm"],iptm=metrics["iptm"],mean_plddt=float(np.mean(metrics["plddt"])),
                    PAE_dimensions=[496,496],ptm_difference_from_paper=metrics["ptm"]-0.777,iptm_difference_from_paper=metrics["iptm"]-0.795),
                original_settings={k:cfg[k] for k in ["version","model_type","num_models","num_recycles","random_seed",
                                                       "num_seeds","use_templates","num_relax","max_seq","max_extra_seq","rank_by"]},
                submitted_a3m=dict(shape_header=input_header,sequence_records=sequence_records,
                                   first_query_equals_full_predicted_and_uniprot_sequences=True),comparisons=output,
                interface_CA_contact_cutoff_angstrom=8,interface_contacts=dict(comparable_residue_pairs=int(pp.size),
                    fresh_human_contacts=int(pp.sum()),experimental_rat_contacts=int(rr.sum()),shared=int(np.logical_and(pp,rr).sum())),
                reference_construct="5UK5 reports five substitutions in its rat Jagged1 construct, including Q182R. Native human Gln182 is observed in both 4CBZ copies.",
                scope="Fresh human JAG1/NOTCH2 prediction compared to the rat NOTCH1/JAG1 crystal structure. The published P232 figure used a historical model and did not release its coordinates. Residue numbering is obtained from each actual model. The 9 modified lysine positions in the rat model use the deposited parent residue.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ["refs","pdb","scores","a3m","jar","out"]:
        ap.add_argument("--"+key,required=True,type=Path)
    ap.add_argument("--prediction-jar-sha256",required=True)
    arg=ap.parse_args()
    result=run(arg.refs.resolve(),arg.pdb.resolve(),arg.scores.resolve(),arg.a3m.resolve(),arg.jar.resolve(),arg.out.resolve(),arg.prediction_jar_sha256)
    (arg.out/"aggregate.json").write_text(json.dumps(result,indent=2)+"\n")
