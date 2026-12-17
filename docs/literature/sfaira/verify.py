"""Compare SfairaCli against pinned observation functions and atlas notebook cells."""
import argparse
import ast
import contextlib
import hashlib
import io
import json
import subprocess
import tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import yaml

PINS = {
    "sf/sfaira/data/dataloaders/obs_utils.py": "03f205d79469ec448a4269a18a3e01a0d06b1fd29834ffb5334839d7535fed54",
    "sf/sfaira/consts/adata_fields.py": "f0ce92eba032d85b0dafcd26fe9028c107aeb3eda612b6f692d8d889af5a2609",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9/human_brain_2019_10x3v2sequencing_kanton_001.yaml": "a2ca0f637df29dd3860a55d61dd66b4bb805ad8d4f8f25b2ee544096f0fafb59",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_022_05279_8/homosapiens_brain_2022_10x3v3_fleck_001.yaml": "3913f60cc497b0ca761a6f27835eea959fbdfc689c71dcef08bc20c001d4133f",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9/human_brain_2019_10x3v2sequencing_kanton_001.py": "d2fb93ce3653d3aa4a14c0fc875a1dd6a7ab30af9812c230ecb552c492cb8988",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_022_05279_8/homosapiens_brain_2022_10x3v3_fleck_001.py": "0ba2ebe8e48f182dc49957647d50c606337eaf68bf6b18eeb53a7390249b1c6a",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9/human_brain_2019_10x3v2sequencing_kanton_001_cell_line.tsv": "233ea36be43e177a1bf7999272ae93ab03dc36e4d5f23050c8d4c850a4434888",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9/human_brain_2019_10x3v2sequencing_kanton_001_cell_type.tsv": "6eb3f9a1cd951b6ccf716394435dd747f3bb56bf632e018a3f8ead69acd043c8",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9/human_brain_2019_10x3v2sequencing_kanton_001_development_stage.tsv": "76f30320fedfc07599961433c60ac31d8748f0465947bec197c4b2bdf09a96dd",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9/human_brain_2019_10x3v2sequencing_kanton_001_sex.tsv": "12e833d9e388f00f5461597570d529338fd7c8d36dca83714908e5ca34ef9e9a",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_022_05279_8/homosapiens_brain_2022_10x3v3_fleck_001_cell_line.tsv": "fbeb14ff9c1268a864e7b5ec8c13c3aa5c5826c7e99363944c70c0915958c5aa",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_022_05279_8/homosapiens_brain_2022_10x3v3_fleck_001_cell_type.tsv": "6bb1a5ac4b5f6f194812514790a0cfc1e6d3368ae3cf4140ef5cc020c8139bc9",
    "sf/sfaira/data/dataloaders/loaders/d10_1038_s41586_022_05279_8/homosapiens_brain_2022_10x3v3_fleck_001_development_stage.tsv": "5bcef3076b64daa81f59ea7fb2eb379a006c70cb6eb179b542605a1ed1707db8",
    "curate.ipynb": "fcd4ae628437d600f621653b49fd01115f6f51d690f9297eabd928707b8ec548"
}
KANTON = "homosapiens_brain_2019_10x3v2_kantonsabina_001_d10_1038_s41586_019_1654_9"
FLECK = "homosapiens_brain_2022_10x3v3_fleckjonassimon_001_d10_1038_s41586_022_05279_8"

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

class Frame:
    """DataFrame container for the subset of AnnData operations used here."""
    def __init__(self,obs):
        self.obs=obs
        self.var=pd.DataFrame()
        self.obsm=self.obsp=None
        self.uns={}
        self.n_obs=len(obs)
        self.shape=(len(obs),0)
    def uns_keys(self):
        return list(self.uns)
    def __getitem__(self,mask):
        return Frame(self.obs.loc[mask])
    def copy(self):
        return Frame(self.obs.copy())

class Vocabulary:
    """Closed test vocabulary. No network ontology fetch."""
    def __init__(self,names):
        self.node_names=list(names)
        self.node_ids=["test_"+n for n in names]
    def is_a_node_name(self,x):
        return x in self.node_names
    def is_a_node_id(self,x):
        return x in self.node_ids
    def convert_to_id(self,x):
        return "test_"+x
    def convert_to_name(self,x):
        return x.removeprefix("test_")

def source_functions(root):
    ns=dict(np=np,pd=pd,Ontology=Vocabulary,OntologyHierarchical=Vocabulary)
    fields=(root/"sf/sfaira/consts/adata_fields.py").read_text(encoding="utf8")
    exec(compile(fields,"adata_fields.py","exec"),ns)
    code=(root/"sf/sfaira/data/dataloaders/obs_utils.py").read_text(encoding="utf8")
    body=ast.parse("from __future__ import annotations\n"+code)
    body.body=[body.body[0]]+[n for n in body.body if isinstance(n,ast.FunctionDef)]
    exec(compile(body,"obs_utils.py","exec"),ns)
    return ns

def fixture(root,folder,loader,ident):
    path=root/next(key for key in PINS if key.endswith("_"+loader+"_001.yaml"))
    meta=yaml.safe_load(path.read_text(encoding="utf8"))
    maps={}
    for p in path.parent.glob(path.stem+"_*.tsv"):
        assert p.relative_to(root).as_posix() in PINS
        tab=pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)
        maps[p.stem[len(path.stem)+1:]]=dict(zip(tab.source,tab.target))
    def cycle(key,i):
        items=list(maps[key])
        return items[i%len(items)]
    rows=[]
    for i in range(77):
        day=cycle("development_stage",i)
        label=cycle("cell_type",i)
        line=cycle("cell_line",i)
        if loader=="kanton":
            rows.append(dict(Stage=day,Sample="S"+str(i%5),Line=line,
                             cl_FullLineage=label if i%2 else None,cl_LineComp=label))
        else:
            lineage,stage=label.split("-",1)
            rows.append(dict(sample="S_"+day+"_"+str(i%5),line=line,lineage=lineage,stage_manual=stage))
    frame=pd.DataFrame(rows,index=["cell"+str(i) for i in range(len(rows))])
    filename=folder/(loader+".tsv")
    frame.to_csv(filename,index_label="cell",sep="\t")
    # Execute the original metadata assignments without loading counts.
    tree=ast.parse(path.with_suffix(".py").read_text(encoding="utf8"))
    fn=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="load")
    stmts=[n for n in fn.body if isinstance(n,ast.Assign) and
           (isinstance(n.targets[0],ast.Subscript) or ast.unparse(n.targets[0])=="day_dict")]
    namespace={"obs":frame,"meta":frame}
    exec(compile(ast.Module(stmts,type_ignores=[]),path.name,"exec"),namespace)
    return dict(id=ident,yaml=str(path),obs=filename.name,loader=loader),meta,frame,maps

def project(ns,entry,meta,frame,maps):
    ids=ns["AdataIdsSfaira"]()
    params={k:None for k in ids.obs_keys}
    params.update({k+"_obs_key":None for k in ids.obs_keys})
    params.update(meta["dataset_or_observation_wise"])
    params.update(meta["dataset_wise"])
    params.update(id=entry["id"],doi=[params["doi_journal"]])
    container=SimpleNamespace(**params)
    terms={k:Vocabulary(list(maps[k].values()) if k in maps else [params[k] or "unknown"])
           for k in ids.ontology_constrained}
    ns["get_ontology"]=lambda k,organism:terms.get(k)
    options=dict(adata_input_ids=ids,adata_target_ids=ids,annotation_container=container,
                 organism="Homo sapiens",dataset_id=entry["id"],keep_id_obs=False,
                 ontology_class_maps={k:maps.get(k) for k in ids.ontology_constrained})
    result=ns["streamline_obs_uns"](Frame(frame.copy()),clean_obs=True,keep_orginal_obs=True,**options)
    raw=ns["streamline_obs_uns"](Frame(frame.copy()),clean_obs=False,keep_orginal_obs=False,**options)
    np.testing.assert_array_equal(result.obs.index,raw.obs.index)
    result.obs["organoid_age_days"]=raw.obs.organoid_age_days.astype(int)
    return result.obs,container

def compare(args,folder):
    ns=source_functions(args.source)
    cells=["".join(c["source"]) for c in json.loads((args.source/"curate.ipynb").read_text(
        encoding="utf8"))["cells"] if c["cell_type"]=="code" and "".join(c["source"])]
    script=dict(np=np,pd=pd)
    for i in (2,3):
        exec(cells[i],script)
    samples=[fixture(args.source,folder,"kanton",KANTON),fixture(args.source,folder,"fleck",FLECK)]
    meta={"dataset_wise":dict(doi_journal=script["dois"][0],author="Test, M",year=2017),
          "dataset_or_observation_wise":dict(bio_sample_obs_key="subject*replicate",
                tech_sample_obs_key="lane",gm_obs_key="model",treatment_obs_key="condition")}
    path=folder/"ready.yaml"
    path.write_text(yaml.safe_dump(meta),encoding="utf8")
    frame=pd.DataFrame(dict(subject=["a","b"]*4,replicate=["1","1","2","2"]*2,
        lane=["blue","green"]*4,organoid_age_days=[4]*8,
        model=["V337M","CHD8_mutant","SUV_mutant","ARID1B_mutant"]+["control"]*4,
        condition=["unknown"]*4+["Estradiol","Androstanolone","unknown","unknown"]),
        index=["x"+str(i) for i in range(8)])
    frame.to_csv(folder/"ready.tsv",sep="\t",index_label="cell")
    samples.append((dict(id="example",yaml=path.name,obs="ready.tsv",loader="ready"),meta,frame,{}))
    frames=[]
    datasets={}
    for entry,meta,frame,maps in samples:
        obs,registry=project(ns,entry,meta,frame,maps)
        frames.append(obs)
        datasets[entry["id"]]=registry
    script.update(univ=SimpleNamespace(datasets=datasets))
    def reference(filtered):
        script["adata"]=Frame(pd.concat(frames))
        with contextlib.redirect_stdout(io.StringIO()):
            for index in ([11,12,13] if filtered else [12,13]):
                exec(cells[index],script)
        return script["adata"].obs
    def run(profile,items,name,expected=0):
        catalog=folder/(name+".tsv")
        pd.DataFrame(items).to_csv(catalog,index=False,sep="\t")
        dest=folder/name
        cmd=[args.java,"-jar",args.jar,"sfaira","curate","--datasets",catalog,
             "--profile",profile,"--out",dest,"--no-config","--no-log"]
        proc=subprocess.run(cmd,capture_output=True,timeout=100)
        if proc.returncode!=expected:
            raise AssertionError((proc.returncode,proc.stderr[-660:]))
        if expected:
            assert not (dest/"observations.tsv").exists()
            assert ("SKIP3" if expected==3 else "FAIL2") in proc.stderr.decode()
        return dest
    entries=[s[0] for s in samples]
    extra=[dict(id=s,yaml="unused.yaml",loader="ready",obs="unused.tsv") for s in script["excluded_ids"]]
    meta={"dataset_wise":{"doi_journal":"unlisted"}}
    (folder/"outside.yaml").write_text(yaml.safe_dump(meta),encoding="utf8")
    extra.append(dict(id="outside",yaml="outside.yaml",obs="unused.tsv",loader="ready"))
    results={}
    for profile in ("standard","hnoca"):
        filtered=profile=="hnoca"
        ref=reference(filtered)
        dest=run(profile,entries+(extra if filtered else []),profile)
        actual=pd.read_csv(dest/"observations.tsv",sep="\t",index_col="cell",dtype=str,keep_default_na=False)
        assert set(ref.columns)==set(actual.columns),set(ref.columns)^set(actual.columns)
        pd.testing.assert_frame_equal(actual,ref[actual.columns].astype(str),check_names=False)
        dropped=pd.read_csv(dest/"excluded.tsv",sep="\t")
        assert set(dropped.cell)==set(pd.concat(frames).index)-set(ref.index)
        summary=pd.read_csv(dest/"datasets.tsv",sep="\t")
        assert (summary.status!="processed").sum()==(len(extra) if filtered else 0)
        results[profile]=dict(retained=len(actual),excluded=len(dropped),fields=actual.size,
                              skipped_datasets=int((summary.status!="processed").sum()))
    run("standard",[dict(entries[0],obs="absent.tsv")],"missing",3)
    run("standard",[entries[0],entries[0]],"duplicate",2)
    return results

def main():
    if not __debug__:
        raise ValueError("Keep Python assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("source","java","jar","out"):
        parser.add_argument("--"+k,type=Path,required=True)
    args=parser.parse_args()
    args.source=args.source.resolve()
    assert all(sha(args.source/f)==h for f,h in PINS.items())
    with tempfile.TemporaryDirectory() as d:
        results=compare(args,Path(d))
    with args.out.open("x",encoding="utf8") as stream:
        json.dump(dict(jar_sha256=sha(args.jar),results=results,missing_input_exit=3,
                       duplicate_dataset_exit=2,source_sha256=PINS),stream,indent=2)
        stream.write("\n")

if __name__=="__main__":
    main()
