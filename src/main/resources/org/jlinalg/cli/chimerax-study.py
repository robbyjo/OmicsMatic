"""Run inside UCSF ChimeraX. Inputs are local data files selected by the Java caller."""
import csv
import json
import os
from pathlib import Path

from chimerax.atomic import AtomicStructure, Residue
from chimerax.core import buildinfo
from chimerax.core.commands import StringArg, run
from chimerax.map import Volume

request=json.loads(Path(os.environ["OMICSMATIC_CHIMERAX_REQUEST"]).read_text(encoding="utf-8"))
out=Path(request["output"])


def command(text):
    return run(session,text)


def table(name,header,rows):
    with (out/name).open("x",newline="",encoding="utf-8") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def one(kind):
    models=session.models.list(type=kind)
    if len(models)!=1:
        raise ValueError("Expected one "+kind.__name__+" in the supplied file; found "+str(len(models)))
    return models[0]


def analyze():
    if buildinfo.version != "1.6.1":
        (out/"unavailable.txt").write_text("Select the qualified ChimeraX 1.6.1 executable.")
        return
    command("open "+StringArg.unparse(request["structure"]))
    model=one(AtomicStructure)
    atoms=model.atoms
    residues=model.residues
    summary={"chimerax":buildinfo.version,"atoms":len(atoms),"residues":len(residues),"chains":sorted(set(residues.chain_ids)),
             "coordinate_sets":model.num_coordsets}
    command("set bgColor white")
    command("hide atoms")
    command("cartoon "+model.atomspec)
    volume=None
    if "map" in request:
        command("open "+StringArg.unparse(request["map"]))
        volume=one(Volume)
        opts=" style surface"
        if "level" in request:
            opts+=" level "+str(request["level"])
        command("volume "+volume.atomspec+opts)
        for surface in volume.surfaces:
            surface.color=(105,145,170,66)
        summary.update(map_grid=list(map(int,volume.data.size)),voxel_size=list(map(float,volume.data.step)),
                       map_origin=list(map(float,volume.data.origin)),levels=[float(s.level) for s in volume.surfaces],
                       level_source="explicit" if "level" in request else "ChimeraX automatic")
    if request["method"]=="domains":
        command("alphafold pae "+model.atomspec+" file "+StringArg.unparse(request["pae"])+
                " plot false colorDomains true connectMaxPae "+str(request["cutoff"])+
                " cluster "+str(request["resolution"])+" minSize "+str(request["min_size"]))
    ca=atoms[(atoms.names=="CA") & (atoms.element_numbers==6) &
             (atoms.residues.polymer_types==Residue.PT_AMINO)]
    ca_by_residue={a.residue:a for a in ca}
    values={}
    if volume is not None and len(ca):
        sampled,outside=volume.interpolated_values(ca.scene_coords,point_xform=None,out_of_bounds_list=True)
        missing=set(map(int,outside))
        values={a.residue:(None if i in missing else float(sampled[i])) for i,a in enumerate(ca)}
        summary["sampled_ca"]=len(ca)-len(missing)
        summary["outside_map_ca"]=len(missing)
    def residue_rows():
        for r in residues:
            a=ca_by_residue.get(r)
            coords=["NA"]*3 if a is None else [float(v) for v in a.scene_coord]
            domain=getattr(r,"pae_domain",None)
            value=values.get(r)
            yield [r.chain_id,r.number,r.insertion_code.strip(),r.name,*coords,
                   "NA" if domain is None else int(domain),"NA" if value is None else value]
    table("residues.tsv",["chain","number","insertion","residue","ca_x","ca_y","ca_z","pae_domain","map_density"],residue_rows())
    if request["method"]=="domains":
        from collections import Counter
        counts=Counter(getattr(r,"pae_domain",None) for r in residues)
        summary["domain_count"]=len(counts)-int(None in counts)
        summary["unassigned_residues"]=counts.pop(None,0)
        table("domains.tsv",["domain","residues"],sorted(counts.items()))
    command("view")
    command("save "+StringArg.unparse(str(out/"view.png"))+
            " width "+str(request["width"])+" height "+str(request["height"])+" supersample 2")
    (out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    (out/"complete").write_text("completed\n")


try:
    analyze()
except Exception as error:
    (out/"error.txt").write_text(str(error).replace("\n"," ")[:1200])
    raise
