"""Replay the published four-site notebook using its own encoding, Keras scoring and a reference-window FASTA."""
import argparse
import ast
import json
from pathlib import Path
import sys
import os
import numpy as np


def original_function(contents, name, namespace):
    tree=ast.parse(contents)
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name)
    module=ast.Module(body=[node])
    exec(compile(module,"<pinned upstream function>","exec"),namespace)


def notebook_functions(nb):
    return "\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"]=="code" and
                     any(line.startswith(("def precision","##Function to prepare")) for line in c["source"]))


def write_sparse_reference(path, events):
    # Mask everything outside the four authenticated windows. The unchanged original workflow
    # addresses each by its true chromosome and original hg19 genomic position.
    grouped={}
    for chrom,pos,seq in events:
        grouped.setdefault(chrom,[]).append((pos,seq))
    with path.open("wb") as out:
        for chrom,items in sorted(grouped.items()):
            out.write((">"+chrom+"\n").encode())
            end=0
            for pos,seq in sorted(items):
                count=pos-75-end
                while count:
                    n=min(count,1<<20)
                    out.write(b"N"*n)
                    count-=n
                out.write(seq.encode())
                end=pos+75
            out.write(b"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--pybedtools-dir",type=Path,help="Optional separate pybedtools and pysam package directory")
    args=p.parse_args()
    args.work.mkdir(parents=True,exist_ok=False)
    from keras.models import load_model
    import keras.backend as K
    if args.pybedtools_dir:
        sys.path.append(str(args.pybedtools_dir))
    import pybedtools
    ns={"np":np,"pybedtools":pybedtools,"K":K}
    notebook=json.loads((args.source/"Notebooks/score_variants.ipynb").read_text())
    source=notebook_functions(notebook)
    for name in ("precision","recall","encode_variant_bedline","score_variant_withregion"):
        original_function(source,name,ns)
    original_function((args.source/"Scripts/util_funcs.py").read_text(),"seq_to_1hot",ns)
    import re
    cell=next("".join(c["source"]) for c in notebook["cells"] if "variant_bed =" in "".join(c["source"]))
    events=[];bed=[]
    for chrom,pos,end,var,ref,alt,strand in re.findall(r"(chr\w+)\s+(\d+)\s+(\d+)\s+(COSN\d+)\s+([ACGT])/([ACGT])\s+([+-])",cell):
        seq=(args.source/(var+".fa")).read_text().splitlines()[1]
        assert pos==end and seq[74]==ref
        events.append((chrom,int(pos),seq));bed.append("\t".join((chrom,pos,end,var,ref+"/"+alt,strand)))
    if len(events)!=4:raise ValueError("Missing original four BedTool observations")
    fasta=args.work/"hg19-observed-windows.fa";write_sparse_reference(fasta,events)
    variants=pybedtools.BedTool("\n".join(bed)+"\n",from_string=True)
    model=load_model(str(args.source/"Results/PARCLIP_models/model_RBPslow.h5"),
                     custom_objects={k:ns[k] for k in ("precision","recall")})
    vals, beds, tensors=ns["score_variant_withregion"](model,0,variants,str(fasta),tr=.1)
    expected=[-.48881015,.26178157,-.34999323,-.17389178]
    if not np.allclose(vals,expected,rtol=0,atol=5.1e-9):
        raise ValueError("Original saved notebook effects differ")
    reg=np.full((2,250,4),.25)
    with (args.work/"source.tsv").open("w") as out:
        out.write("id\tref_score\talt_score\tdelta\n")
        for b,t,v in zip(beds,tensors,vals):
            pred=model.predict([t,reg])[:,0]
            out.write("{}\t{:.17g}\t{:.17g}\t{:.17g}\n".format(b[3],pred[0],pred[1],v))
    (args.work/"status.json").write_text(json.dumps({"status":"PASS","n":4,"saved_signed_deltas":expected,
        "max_absolute_difference_from_printed_notebook":max(abs(float(x)-y) for x,y in zip(vals,expected)),
        "reference":"Only four original 150-base hg19 windows populated; all other positions masked."},indent=2)+"\n")


if __name__=="__main__":
    main()
