"""Read library-wide and per-length P-site offsets from Extended Data Fig. 1j (original PDF page 15)."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image


def groups(a):
    return [i for i in np.split(a, np.where(np.diff(a) != 1)[0]+1) if len(i)]


def run(stage, pdfimages):
    work = stage/"analysis"
    if not (work/"ED1-000.png").is_file():
        subprocess.run([str(pdfimages),"-f","15","-l","15","-png",str(stage/"refs/PMC13043293.1.pdf"),str(work/"ED1")],check=True)
    rgb = np.asarray(Image.open(work/"ED1-000.png").convert("RGB"))
    assert rgb.shape == (4815,4197,3)
    measures = []
    for left, zero_guess, sample in zip((141,1054,1956,2872),(553,1466,2368,3284),("GSM8196133","GSM8196134","GSM8196131","GSM8196132")):
        border = rgb[:,left,:]
        ys=np.flatnonzero((border.max(axis=1)<212)&(np.ptp(border,axis=1)<15)&(np.arange(len(border))>3220))
        spans=[g for g in groups(ys) if len(g)>140]
        assert len(spans)==5
        for length,g in zip(range(27,32),spans):
            top,bottom=int(g.min()),int(g.max())
            choices=[]
            for offset in (1,2,3,4):
                ticks=np.flatnonzero((rgb[bottom+offset:bottom+offset+2,left+3:left+805].max(2)<170).any(0))+left+3
                centres=np.array([t.mean() for t in groups(ticks) if len(t)<6])
                if len(centres)<7:continue
                zero=float(centres[np.argmin(abs(centres-zero_guess))])
                diffs=np.diff(centres);good=diffs[(diffs>59)&(diffs<75)]
                if len(good)>5 and abs(zero-zero_guess)<4:
                    choices.append((len(good),zero,float(np.median(good))/5))
            _,zero,step=max(choices)
            assert abs(zero-zero_guess)<4 and 12<step<15
            panel=rgb[top+6:bottom-6].astype(np.int16)
            output=dict(sample=sample,length=length,pixels_per_nt=step,origin_px=zero)
            for side,a,b in (("5",int(zero)-220,int(zero)-105),("3",int(zero)+160,int(zero)+270)):
                strip=panel[:,a:b]
                black=(strip.max(2)<110).sum(0)
                x=a+int(black.argmax())
                cr=rgb[top+2:top+10,a:b].astype(np.int16)
                colour=(cr[:,:,0]-cr[:,:,1]>28 if side=="5" else cr[:,:,2]-cr[:,:,0]>28).sum(0)
                possible=np.flatnonzero(colour>=2)
                assert len(possible) and len(possible)<12,(sample,length,side,possible)
                solid=float(a+np.average(possible,weights=colour[possible]))
                outsign=-1 if side=="5" else 1
                for label,center in (("library_guide",x),("corrected",solid)):
                    pos=outsign*(center-zero)/step
                    assert abs(pos-round(pos))<.21,(sample,length,label,side,pos)
                    output[label+"_from_"+side]=round(pos)
            assert output["corrected_from_5"]+output["corrected_from_3"]==length-1
            assert output["library_guide_from_5"]+output["library_guide_from_3"]==length-1
            measures.append(output)
    with (work/"published-offsets.tsv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=measures[0],delimiter="\t");w.writeheader();w.writerows(measures)
    (stage/"STUDY-FIGURE.json").write_text(json.dumps(dict(status="PASS",panel="Extended Data Fig. 1j",rows=measures,
        procedure="Measure the printed tick spacing independently for each panel. Black dotted lines are the library-wide best offset and its paired opposite-end coordinate. Colored solid verticals denote the per-length corrected offsets. Upstream riboWaltz 2.0 psite plotting source distinguishes them from its colored dashed temporary offsets. Raw uncorrected offsets are not digitized.",
        replicate_pearson_printed={"f_total_transcripts":.995,"g_total_codons":.934,"h_ip_transcripts":.994,"i_ip_codons":.921}),indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--pdfimages",default="pdfimages");a=p.parse_args()
    run(a.stage,a.pdfimages)
