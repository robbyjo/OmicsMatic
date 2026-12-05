"""Exercise original fragment QC on matching TSSs in minimal GFF3 and GTF files."""
import argparse
import json
from pathlib import Path

import numpy as np
import snapatac2 as snap
from importlib.metadata import version


def run(data, out):
    edition=version("snapatac2")
    out.mkdir(parents=True,exist_ok=False)
    transcripts=[]
    with (data/"genes.gff3").open() as f:
        for line in f:
            if line.startswith("#"):continue
            cols=line.rstrip("\n").split("\t")
            if cols[2]=="transcript":
                transcripts.append(cols[:8])
    # Hold TSS positions and strand fixed while varying only the final field syntax.
    paths={"gff3":out/"transcripts.gff3","gtf":out/"transcripts.gtf"}
    for kind,path in paths.items():
        with path.open("w") as f:
            if kind=="gff3":f.write("##gff-version 3\n")
            for i,row in enumerate(transcripts):
                attr=("ID=t%d" % i) if kind=="gff3" else ('gene_id "g%d"; transcript_id "t%d";' % (i,i))
                f.write("\t".join(row+[attr])+"\n")
    sizes=dict((k,int(v)) for k,v in (line.split("\t") for line in (data/"chrom.sizes").read_text().splitlines()))
    result, errors={},{}
    for kind,path in paths.items():
        try:
            if edition=="1.99.99.3":
                ad=snap.pp.import_data(str(data/"fragments.tsv"),str(path),sizes,output=str(out/(kind+".h5ad")),
                        min_num_fragments=0,min_tsse=0,sorted_by_barcode=False,n_jobs=1)
            else:
                ad=snap.pp.import_data(data/"fragments.tsv",gene_anno=path,chrom_size=sizes,file=out/(kind+".h5ad"),
                        min_num_fragments=0,min_tsse=0,sorted_by_barcode=False,n_jobs=1)
            result[kind]=dict(zip(list(ad.obs_names),np.asarray(ad.obs["tsse"],dtype=float)))
            if edition=="1.99.99.3":ad.file.close()
            else:ad.close()
        except BaseException as error:
            errors[kind]=type(error).__name__+": "+str(error)
    comparisons={}
    if set(result)==set(paths):
        names=sorted(result["gff3"])
        if names!=sorted(result["gtf"]):raise ValueError("Barcode axes differ.")
        a=np.array([result["gff3"][x] for x in names])
        b=np.array([result["gtf"][x] for x in names])
        comparisons=dict(cells=len(names),positive_enrichment_in_both=int(((a>0)&(b>0)).sum()),
            maximum_absolute_difference=float(np.max(np.abs(a-b))),
            exact_all_enrichment_values=bool(np.array_equal(a,b,equal_nan=True)))
    receipt=dict(version=edition,original_transcript_lines=len(transcripts),
        inputs={"gff3":"GFF3 transcript attribute ID=tN","gtf":'GTF gene_id "gN"; transcript_id "tN";'},
        completed_formats=sorted(result),errors=errors,comparison=comparisons)
    (out/"comparison.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    run(a.inputs,a.output)
