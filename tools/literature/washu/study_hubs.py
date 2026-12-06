"""Make the bounded original browser hubs and exact deposited-session URL mapping."""
import argparse
import json
from pathlib import Path


def hubs(refs,out):
    out.mkdir(exist_ok=True,parents=True)
    projection=[dict(type="genomealign",name=f"{s} to hg38",querygenome=s,url=f"hg38_{s}_axt.gz",showOnHubLoad=True)
                for s in ("rheMac10","calJac4","mm10")]
    def atac(species,assembly,label,color):
        return dict(type="bigwig",name=label+"_L2_3_IT_ATAC_RPKM",url=species+"-L2_3_IT_ATAC_RPKM.bw",
                    metadata=dict(genome=assembly),options=dict(color=color))
    tracks={"p053-all":projection,"p053-macaque":projection[:1],
            "p053-atac":[atac("human","hg38","Human","#66c2a5"),projection[0],
                         atac("macaque","rheMac10","Rhesus Macaque","#3288bd")],
            "p089":[dict(type="hic",name="4DN GM12878",url="4DNFI1UEG1HD.hic",options=dict(binSize=5000,normalization="NONE"))]}
    for name,contents in tracks.items():
        (out/(name+".json")).write_text(json.dumps(contents))
    preserved=json.loads((refs/"P046-session.json").read_text())
    selected=[]
    replacements=[]
    for i,track in enumerate(preserved["tracks"],1):
        if track["type"]=="longrange":
            selected.append(str(i))
            for u in (track["url"],track["url"]+".tbi"):
                filename=u.rsplit("/",1)[-1]
                assert (refs/filename).is_file()
                replacements.append(f"{u}\t{filename}")
    (out/"p046-selection.tsv").write_text("track_index\n"+"\n".join(selected)+"\n")
    (out/"p046-map.tsv").write_text("url\tpath\n"+"\n".join(replacements)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("refs",type=Path)
    ap.add_argument("out",type=Path)
    a=ap.parse_args()
    hubs(a.refs,a.out)
