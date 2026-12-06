"""Validate deposited human apoB coordinates and the JAG1 study's published structural references."""
import argparse
from collections import Counter
import csv
import hashlib
import itertools
import json
from pathlib import Path
import re
import subprocess

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
import numpy as np
import pymupdf
from scipy.spatial.distance import euclidean

from study_materials import TABLES


def model(refs, name):
    cif = MMCIF2Dict(str(refs / (name + ".cif")))
    def columns(prefix, names):
        return zip(*(cif[prefix + "." + n] for n in names.split()))
    sites, auth_for_seq = {}, {}
    modified={}
    if "_pdbx_struct_mod_residue.label_asym_id" in cif:
        modified={(c,s,i):parent for c,s,i,parent in columns("_pdbx_struct_mod_residue","label_asym_id label_seq_id label_comp_id parent_comp_id")}
    for kind, atom, ch, seq, residue, amino, x, y, z, alt, occ, ins, mdl in columns(
        "_atom_site", "group_PDB label_atom_id label_asym_id label_seq_id auth_seq_id label_comp_id Cartn_x Cartn_y Cartn_z label_alt_id occupancy pdbx_PDB_ins_code pdbx_PDB_model_num"
    ):
        if (kind != "ATOM" and (ch,seq,amino) not in modified) or atom != "CA" or mdl != "1" or ins not in (".", "?"):
            continue
        amino=modified.get((ch,seq,amino),amino)
        key = (ch, int(residue))
        priority = (float(occ), alt in (".", "A"))
        if key not in sites or priority > sites[key][2]:
            sites[key] = (np.array([x, y, z], dtype=float), amino, priority)
            auth_for_seq[ch, int(seq)] = int(residue)
    chain_entity = dict(columns("_struct_asym", "id entity_id"))
    seqs = {entity:"".join(seq.split()) for entity,seq in columns("_entity_poly","entity_id pdbx_seq_one_letter_code_can")}
    return dict(sites=sites,auth=auth_for_seq,sequences={ch:seqs[e] for ch,e in chain_entity.items() if e in seqs},
                revisions=sorted(set(cif.get("_pdbx_audit_revision_category.category", []))))


def table(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def distance(m, pair):
    c, a, d, b = pair
    if (c, a) not in m["sites"] or (d, b) not in m["sites"]:
        return None
    return euclidean(m["sites"][c, a][0], m["sites"][d, b][0])


def write_pairs(path, pairs):
    with path.open("w", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["id","chain1","residue1","chain2","residue2"])
        for i,pair in enumerate(pairs,1):
            out.writerow([i,*pair])


def align_sequences(mobile, ref, mc, rc):
    aligner = Align.PairwiseAligner(mode="global")
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    match = aligner.align(mobile["sequences"][mc], ref["sequences"][rc])[0]
    pairs, identities = [], 0
    for i,j in match.indices.T:
        if i < 0 or j < 0:
            continue
        a, b = mobile["auth"].get((mc,int(i+1))), ref["auth"].get((rc,int(j+1)))
        if a is not None and b is not None:
            pairs.append((mc,a,rc,b))
            identities += int(mobile["sites"][mc,a][1] == ref["sites"][rc,b][1])
    return pairs, identities


def fit_residuals(mobile, ref, pairs):
    a = np.array([mobile["sites"][mc,i][0] for mc,i,rc,j in pairs])
    b = np.array([ref["sites"][rc,j][0] for mc,i,rc,j in pairs])
    x,y = a-a.mean(axis=0), b-b.mean(axis=0)
    u,_,v = np.linalg.svd(x.T @ y)
    rot = u @ np.diag([1.,1.,np.sign(np.linalg.det(u @ v))]) @ v
    return np.linalg.norm(x @ rot-y,axis=1)


def native(jar, operation, args, out):
    subprocess.run(["java","-jar",str(jar),"colabfold",operation,*map(str,args),"--out",str(out)],check=True)


def numbers(values):
    return dict(rows=len(values),minimum=float(min(values)),maximum=float(max(values)),median=float(np.median(values)))


def study(refs, out, jar):
    out.mkdir(parents=True,exist_ok=False)
    models={n:model(refs,n) for n in ["9EA7","9EAG","9E9R","4CBZ","5UK5"]}
    source={n:table(refs/(n+".csv")) for n in TABLES}
    def key(row):
        return int(row["Residue1"]), int(row["Residue2"])
    sets={n:set(map(key,rr)) for n,rr in source.items()}
    large,small,common,large_only,small_only=(sets[k] for k in TABLES)
    assert large & small == common and large-small == large_only and small-large == small_only
    ids=sorted(large|small)
    links=[("A",i,"A",j) for i,j in ids]
    scalar_results={}
    def distances(n,label,pairs):
        file=out/(label+"-pairs.tsv")
        write_pairs(file,pairs)
        values=[distance(models[n],r) for r in pairs]
        data=dict(pairs=len(pairs),observed=sum(v is not None for v in values))
        if jar:
            folder=out/label
            native(jar,"distances",["--model",refs/(n+".cif"),"--pairs",file],folder)
            with next(folder.rglob("distances.tsv")).open() as stream:
                rows=list(csv.DictReader(stream,delimiter="\t"))
            assert len(rows)==len(values)
            errors=[]
            for i,(row,v,pair) in enumerate(zip(rows,values,pairs),1):
                assert row["id"]==str(i)
                assert (row["chain1"],int(row["residue1"]),row["chain2"],int(row["residue2"]))==pair
                assert not row["insertion1"] and not row["insertion2"]
                for end,site in [(1,pair[:2]),(2,pair[2:])]:
                    if site in models[n]["sites"]:
                        assert row["amino"+str(end)]==seq1(models[n]["sites"][site][1])
                if v is None:
                    assert row["status"].startswith("MISSING") and row["distance_angstrom"]=="NA"
                else:
                    assert row["status"]=="OK"
                    errors.append(abs(float(row["distance_angstrom"])-v))
            assert max(errors,default=0) <= 0.00001
            data.update(native_rows=len(rows),ordered_coordinates_and_present_amino_acids_equal=True,
                        max_abs_error_angstrom=max(errors,default=0.))
        scalar_results[label]=data
        return values
    calculated={}
    for n in ["9EA7","9EAG","9E9R"]:
        calculated[n]=dict(zip(ids,distances(n,"apob-"+n,links)))
    lysine_geometry={}
    proximal={}
    for n in ["9EA7","9EAG"]:
        observed=sorted(i for (c,i),(_,aa,_) in models[n]["sites"].items() if c=="A" and aa=="LYS")
        all_pairs=list(itertools.combinations(observed,2))
        lengths=distances(n,"all-lysines-"+n,[("A",i,"A",j) for i,j in all_pairs])
        proximal[n]={pair for pair,length in zip(all_pairs,lengths) if length<=20}
        lysine_geometry[n]=dict(observed_lysines=len(observed),all_pairs=len(lengths),within_20_angstrom=len(proximal[n]))
    lysine_geometry["either_full_model_within_20"]=len(proximal["9EA7"]|proximal["9EAG"])
    lysine_geometry["both_full_models_within_20"]=len(proximal["9EA7"]&proximal["9EAG"])
    per_table={}
    for name,rows in source.items():
        cols={k.replace(" ",""):k for k in rows[0]}
        tests={}
        for tag, pdb in [("CADistancemod1","9EA7"),("CADistancemod2","9EAG")]:
            errors=[abs(calculated[pdb][key(row)]-float(row[cols[tag]])) for row in rows]
            tests[pdb]=dict(**numbers(errors),within_rounding_0_05_angstrom=sum(e<=0.05000001 for e in errors))
        assert all(abs(key(r)[1]-key(r)[0])==int(r["Sequence Distance"]) for r in rows)
        per_table[name]=tests
    union_table={key(r):r for n in TABLES[:2] for r in source[n]}
    union_comparison={}
    for tag,n in [("CA Distance mod1","9EA7"),("CA Distance mod2","9EAG")]:
        errors=[abs(calculated[n][pair]-float(row[tag])) for pair,row in union_table.items()]
        union_comparison[n]=dict(**numbers(errors),within_rounding_0_05_angstrom=sum(e<=0.05000001 for e in errors))
    high=[r for r in source[TABLES[2]] if float(r["Spectral Count"])>=20]
    domain={}
    for category in ["all",*sorted({r["Domain Association"] for r in high})]:
        filtered=high if category=="all" else [r for r in high if r["Domain Association"]==category]
        paper=[float(r["CA Distance"]) for r in filtered]
        source_min=[min(float(r["CA Distance mod1"]),float(r["CA Distance mod 2"])) for r in filtered]
        derived=[min(calculated["9EA7"][key(r)],calculated["9EAG"][key(r)]) for r in filtered]
        domain[category]=dict(n=len(filtered),stored_equals_minimum=sum(abs(a-b)<1e-8 for a,b in zip(paper,source_min)),
                              paper_20=sum(v<=20 for v in paper),paper_50=sum(v<=50 for v in paper),
                              deposited_20=sum(v<=20 for v in derived),deposited_50=sum(v<=50 for v in derived))
    hotspots=[167,182,184,269,285,286,287,288]
    nominated={}
    for name,ch in [("4CBZ","A"),("4CBZ","B"),("5UK5","B")]:
        pairs=[(ch,i,ch,j) for i,j in itertools.combinations(hotspots,2)]
        vals=distances(name,"jag1-"+name+"-"+ch,pairs)
        nominated[name+"-"+ch]=dict(selected_residue_names=[models[name]["sites"][ch,i][1] for i in hotspots],
                                  trp167_to_182_CA_angstrom=vals[0],trp167_to_arg184_CA_angstrom=vals[1])
    mapped={}
    def fit(label,mn,rn,pairs,identities):
        data=fit_residuals(models[mn],models[rn],pairs)
        rec=dict(mapped_residues=len(data),matching_residue_identities=identities,rmsd_angstrom=float(np.sqrt(np.mean(data**2))),
                 median_deviation_angstrom=float(np.median(data)),max_deviation_angstrom=float(np.max(data)))
        path=out/(label+"-pairs.tsv")
        write_pairs(path,pairs)
        if jar:
            folder=out/label
            native(jar,"compare-structures",["--model",refs/(mn+".cif"),"--reference",refs/(rn+".cif"),"--pairs",path],folder)
            with next(folder.rglob("residuals.tsv")).open() as stream:
                native_rows=list(csv.DictReader(stream,delimiter="\t"))
            assert len(native_rows)==len(data)
            distance_key=next(k for k in native_rows[0] if k in ("residual_angstrom","deviation_angstrom","distance_angstrom"))
            errors=[abs(float(row[distance_key])-r) for row,r in zip(native_rows,data)]
            assert max(errors)<0.00002
            rec.update(native_residuals=len(errors),max_abs_residual_error_angstrom=float(max(errors)))
        mapped[label]=rec
    for rn,rc in [("4CBZ","B"),("5UK5","B")]:
        pairs,identities=align_sequences(models["4CBZ"],models[rn],"A",rc)
        fit("jag1-apo-A-to-"+rn+"-B","4CBZ",rn,pairs,identities)
    for rn in ["9E9R","9EAG"]:
        pairs=[("A",i,"A",i) for c,i in sorted(models[rn]["sites"]) if c=="A" and (c,i) in models["9EA7"]["sites"]]
        fit("apob-primary-to-"+rn,"9EA7",rn,pairs,sum(models["9EA7"]["sites"][c,i][1]==models[rn]["sites"][d,j][1] for c,i,d,j in pairs))
    with pymupdf.open(refs/"P232-supplement.pdf") as doc:
        t=doc[13].get_text(sort=True)
    scores=dict((v,float(score)) for v,score in re.findall(r"(?m)^\s*(WT|C\d+W)\b[^\n]*?\b(0\.\d+)\s*$",t))
    assert len(scores)==9 and scores["WT"]==0.665
    with pymupdf.open(refs/"P232.pdf") as doc:
        txt=" ".join(" ".join(page.get_text().split()) for page in doc)
    assert "0.777" in txt and "0.795" in txt
    fasta=(refs/"P04114.fasta").read_text().splitlines()
    seq="".join(fasta[1:]); bounds=[[1,1820],[1681,3500],[3361,4563]]
    assert len(seq)==4563
    nonlysine=[dict(residues=[i,j],amino_acids=[seq[i-1],seq[j-1]]) for i,j in ids if seq[i-1]!="K" or seq[j-1]!="K"]
    return dict(status="PASS",jar_sha256=(hashlib.sha256(jar.read_bytes()).hexdigest() if jar else None),
                p028=dict(fragment_ranges_1based_inclusive=bounds,fragment_lengths=[b-a+1 for a,b in bounds],
                          overlaps=[140,140],precursor_sequence_length=len(seq),unique_crosslinks=len(ids),
                          common_crosslinks=len(common),high_spectral_count_common=len(high),reported_pairs_with_nonlysine_endpoints=nonlysine,
                          rows_per_table={k:len(v) for k,v in source.items()},author_table_vs_deposited_coordinates=per_table,
                          unique_published_pair_vs_deposited_coordinate=union_comparison,
                          all_lysine_geometry=lysine_geometry,
                          high_confidence_common_by_domain=domain,
                          deposited_model_summaries={n:dict(CA_positions=len(models[n]["sites"]),
                              first_and_last_precursor_positions=[min(i for ch,i in models[n]["sites"]),max(i for ch,i in models[n]["sites"])],
                              reported_revision_categories=models[n]["revisions"]) for n in calculated},
                          role="Cryo-EM/MD-refined deposited coordinates, after ColabFold initialization."),
                p232=dict(published_complex=dict(pTM=0.777,ipTM=0.795,weighted_score_from_published_scalars=0.7914),
                          published_table_S4_pTM=scores,variants_above_WT=[k for k,v in scores.items() if v>scores["WT"]],
                          nominated_residue_positions=hotspots,reference_geometry=nominated,
                          role="4CBZ is an experimental human apo JAG1 reference. 5UK5 is a rat JAG1–NOTCH1 experimental complex. The historical authors' human JAG1–NOTCH2 coordinates and full raw confidence files were absent from the linked deposit and published supplements."),
                coordinate_distances=scalar_results,structure_fits=mapped,
                alignment_rule="First global BLOSUM62 alignment of deposited polymer sequences, gap open -10, extension -0.5, intersect mapped observed Cα records. Human apoB refinements use matched precursor residue numbers. All fits use one optimal proper rigid rotation with no outlier rejection.",
                independent_source="Biopython 1.85 MMCIF2Dict, SciPy Euclidean distance and NumPy SVD; original deposited coordinates and full author crosslink tables.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("refs",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--jar",type=Path)
    args=ap.parse_args()
    result=study(args.refs.resolve(),args.out.resolve(),args.jar.resolve() if args.jar else None)
    (args.out/"aggregate.json").write_text(json.dumps(result,indent=2,default=lambda x:x.item())+"\n")
