"""Check the three human LDL structures and density maps and the public human MTTP control."""
import csv
import gc
import hashlib
import json
import sys
from pathlib import Path

import gemmi
import networkx as nx
import numpy as np
from PIL import Image


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def check_image(path):
    with Image.open(path) as im:
        rgb=np.asarray(im.convert("RGB"))
        count=int(np.sum(np.min(rgb,axis=2)<242))
        if rgb.shape!=(600,800,3) or count<1000:
            raise ValueError("Missing or empty rendered molecular image: "+str(path))
        return count


def check_scene(runs,name,structure,volume):
    out=runs/name/"results"
    model=gemmi.read_structure(structure)[0]
    ca={(chain.name,r.seqid.num,r.seqid.icode.strip()):a for chain in model for r in chain
        if gemmi.find_tabulated_residue(r.name).is_amino_acid() for a in r if a.name=="CA" and a.element.name=="C"}
    result=rows(out/"residues.tsv")
    original=gemmi.read_ccp4_map(volume,setup=True).grid if volume else None
    maximum_coord=0.
    maximum_density=0.
    sampled=0
    seen=set()
    for row in result:
        key=(row["chain"],int(row["number"]),row["insertion"])
        if key in seen:raise ValueError("Duplicate residue identifier")
        seen.add(key)
        if key not in ca:
            assert row["ca_x"]=="NA"
            continue
        pos=ca[key].pos
        xyz=[float(row[k]) for k in ("ca_x","ca_y","ca_z")]
        maximum_coord=max(maximum_coord,max(abs(a-b) for a,b in zip(xyz,[pos.x,pos.y,pos.z])))
        if original is not None:
            value=original.interpolate_value(pos)
            maximum_density=max(maximum_density,abs(float(row["map_density"])-value))
            sampled+=1
    summary=json.loads((out/"summary.json").read_bytes())
    assert ca.keys()<=seen and len(result)==summary["residues"] and maximum_coord<0.0001 and maximum_density<0.0001
    assert not volume or sampled==len(ca)==summary["sampled_ca"] and summary["outside_map_ca"]==0
    return dict(structure=structure,density_map=volume,coordinate_sets=summary["coordinate_sets"],residues=len(result),
                compared_ca=len(ca),compared_density=sampled,max_coordinate_difference_angstrom=maximum_coord,
                max_density_difference=maximum_density,contours=summary.get("levels"),resolution_of_contour=summary.get("level_source"),
                nonbackground_pixels=check_image(out/"view.png"))


def check_domains(runs,name,cutoff,resolution,min_size):
    matrix=np.asarray(json.loads(Path("mttp-pae.json").read_bytes())[0]["predicted_aligned_error"],dtype=np.float32)
    graph=nx.Graph()
    graph.add_nodes_from(range(len(matrix)))
    # Each distinct pair uses the smaller of the two directional errors.
    for i in range(len(matrix)):
        distances=np.minimum(matrix[i],matrix[:,i])
        for j in np.flatnonzero(distances<cutoff):
            if j>i:graph.add_edge(i,int(j),weight=np.float32(1)/max(np.float32(.2),distances[j]))
    communities=nx.algorithms.community.greedy_modularity_communities(graph,weight="weight",resolution=resolution)
    expected=[set(group) for group in communities if len(group)>=min_size]
    out=runs/name/"results"
    result=rows(out/"residues.tsv")
    assert len(result)==len(matrix)
    observed={}
    for i,row in enumerate(result):
        assert row["chain"]=="A" and int(row["number"])==i+1
        if row["pae_domain"]!="NA":observed.setdefault(int(row["pae_domain"]),set()).add(i)
    assert set(map(frozenset,observed.values()))==set(map(frozenset,expected))
    sizes={int(r["domain"]):int(r["residues"]) for r in rows(out/"domains.tsv")}
    assert sizes=={i:len(x) for i,x in observed.items()}
    return dict(residues=len(matrix),domains=len(expected),sizes=sorted(sizes.values(),reverse=True),
                unassigned=len(matrix)-sum(sizes.values()),membership_differences=0,cutoff_angstrom=cutoff,
                resolution=resolution,min_size=min_size,nonbackground_pixels=check_image(out/"view.png"))


def main():
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path("qualified")
    destination=Path(sys.argv[2]) if len(sys.argv)>2 else Path("QUALIFICATION.json")
    runs={}
    for name,model,volume in [("primary","9EA7","emd_47801.map.gz"),("alternative","9EAG","emd_47801_additional_1.map.gz"),
                              ("focused","9E9R","emd_47801_additional_2.map.gz"),("model-only","9EA7",None)]:
        runs[name]=check_scene(folder,name,model+".cif.gz",volume)
        gc.collect()
    assert runs["primary"]["contours"]==[.182]
    domains={"default":check_domains(folder,"domains",5,.5,10),"custom":check_domains(folder,"domains-custom",3,1,20)}
    with Path("chimerax.jar").open("rb") as f:jar=hashlib.file_digest(f,"sha256").hexdigest()
    result=dict(qualified_on="2026-12-04",packaged_jar_sha256=jar,runtime="UCSF ChimeraX 1.6.1, 2023-05-09",
                academic_distribution_sha256="a63ece02f4318c743e8cb715dc61625c159a695feb429043ea5dc0c356ce7bc7",
                p028_doi="10.1038/s41586-024-08467-w",emdb="EMD-47801",scenes=runs,
                pae_control=dict(protein="Human microsomal triglyceride transfer protein",uniprot="P55157",
                    alphafold_entry="AF-P55157-F1",version=6,profiles=domains),
                independent_libraries=dict(gemmi=gemmi.__version__,networkx=nx.__version__),
                remaining="The paper-specific 1–1820 apoB prediction-error matrix, selected ColabFold model and original camera/session settings were not in the cited deposits. "
                          "The MTTP control verifies PAE segmentation; the domains of apoB Extended Data Fig. 9c remain unverified.")
    destination.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
