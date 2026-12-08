"""Recover the published P179 figure-band lengths from original embedded RGBs, retaining raster-scale uncertainty."""
import argparse,collections,hashlib,json,os,re,subprocess
from itertools import groupby
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from xml.etree import ElementTree as E
Image.MAX_IMAGE_PIXELS=100000000

def rows_for_reference(arr):
    small=arr[:,::10,:].astype(float);r,g,b=small.transpose((2,0,1))
    # Reference gradients contain many orange shades absent from flat read rectangles.
    hits=np.where(((r>=253)&(g>188)&(g<242)&(b+3<g)).sum(1)>9)[0]
    blocks=np.split(hits,np.where(np.diff(hits)>3)[0]+1)
    return [int(q[0]) for q in blocks if len(q)>16]

def intervals(row,kind):
    rgb=[tuple(map(int,x))for x in row[::8]]
    if kind=="orange":candidates=[x for x in rgb if x[0]>=250 and x[0]>x[1]+15 and x[1]>x[2]+4]
    else:candidates=[x for x in rgb if x[1]>x[0]+22 and x[1]>x[2]+7 and x[0]>100]
    if not candidates:return []
    col=collections.Counter(candidates).most_common(1)[0][0]
    xs=np.where(np.all(row==col,axis=1))[0]
    # Remove black type/antialias gaps, but never coalesce distant plot components.
    return [(int(s[0]),int(s[-1]))for s in np.split(xs,np.where(np.diff(xs)>300)[0]+1)if len(s)>18]

def main(root):
    root=root.resolve();src=root/'refs/mmc1.pdf';base=root/'figures';base.mkdir(exist_ok=True)
    pop=Path.home()/'.local/opt/omicsmatic/snapatac-legacy/1.0.0/bin/pdfimages'
    paths=sorted(base.glob("patient-*.png"))
    if len(paths)!=24:
        subprocess.run([pop,'-f','12','-l','16','-png',src,base/'patient'],check=True)
    assert len(list(base.glob("patient-*.png")))==24
    details=[];montage=Image.new('RGB',(440,24*42),'white');pen=ImageDraw.Draw(montage)
    for j in range(12):
        fig=j+2;im=Image.open(base/f"patient-{2*j:03d}.png").convert("RGB")
        a=np.asarray(im);ys=rows_for_reference(a);assert len(ys)==2,(fig,ys)
        lengths=[]
        first_start=intervals(a[ys[0]+3],"orange")[0][0]
        # The arrow starts after a one-base margin plus fifty displayed flanking bases.
        px=min((62.5,78.125,93.75),key=lambda k:abs(k-3*(first_start-2)/51))
        assert abs(px-3*(first_start-2)/51)<.2
        for i,y in enumerate(ys):
            blocks=[]
            for kind in ("orange","green"):
                bounds=intervals(a[y+3],kind)
                if not bounds:continue
                assert len(bounds)==1,(fig,kind,bounds)
                x0,x1=bounds[0];frac=(x1-x0+1)/px;count=round(frac)
                assert abs(count-frac)<.12,(fig,i,kind,frac)
                blocks.append((kind,count))
                # Extract only the count labels above the arrows for a human visual readback.
                center=(x0+x1)//2
                label=im.crop((center-210,max(y-90,0),center+210,max(y-90,0)+64)).resize((178,29))
                left=44+(len(blocks)-1)*194;top=(j*2+i)*42
                montage.paste(label,(left,top+5))
                pen.text((1,top+12),f'S{fig} {i+1}',fill='black')
            assert len(blocks)==(2 if fig<=9 else 1)
            lengths.append([v for k,v in blocks])
        details.append(dict(figure=f"S{fig}",haplotype_repeat_block_lengths=lengths,raster_dimensions=list(im.size),pixels_per_triplet=px,raw_png_sha256=hashlib.sha256((base/f"patient-{2*j:03d}.png").read_bytes()).hexdigest()))
    montage.save(base/'header-labels.png')
    # Independently transcribed from every visible unit label in the 12 original raster panels.
    visual=[[[14,6],[53,47]],[[14,6],[43,28]],[[11,6],[57,51]],[[14,6],[67,63]],[[14,6],[46,49]],[[11,6],[56,48]],[[14,6],[56,41]],[[14,6],[59,48]],[[21],[52]],[[21],[42]],[[18],[56]],[[21],[72]]]
    assert [r['haplotype_repeat_block_lengths']for r in details]==visual
    pairs={}
    for table in E.parse(root/'refs/PMC10806739.1.xml').iter('table-wrap'):
        rows=table.findall('.//tr')
        families=[''.join(c.itertext()).strip() for c in rows[0]]
        fam=[name.split()[-1] for c,name in zip(rows[0],families) if name for _ in range(int(c.get('colspan','1')))]
        ids=[''.join(c.itertext()).strip()for c in rows[1]][1:]
        nums=[[''.join(c.itertext()).strip()for c in row][1:] for row in rows if 'Short-read' in ''.join(row[0].itertext())]
        assert len(nums)==2 and len(fam)==len(ids)
        for family,id_,a,b in zip(fam,ids,*nums):
            if a.isdigit()and b.isdigit():pairs[(family,id_)]=sorted([int(a),int(b)])
    figkeys=[('1','III:1'),('1','III:2'),('1','IV:1'),('2','IV:1'),('3','III:1'),('3','IV:1'),('4','IV:1'),('5','III:1')]
    observed=[pairs[k]for k in figkeys];forced=[[sum(b)+1 for b in x]for x in visual[:8]];unforced=[[b[0]for b in x]for x in visual[8:]]
    assert len(pairs)==10 and all(a[0]==b[0]and a[1]>b[1]for a,b in zip(forced,observed)) and unforced==observed[:4]
    txt=(root/'refs/supplement.txt').read_text();compact=' '.join(txt.split())
    assert 'short-read data, Figures S2- S13' in compact and 'long-read data, Figures S14 and S15' in compact and '52 units was close to the 54 units' in compact
    data=dict(status="PASS",source_pdf_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),short_read_REViewer_figures=12,fixed_interruption_figures=8,unforced_interruption_figures=4,distinct_expansion_carriers_depicted=8,long_read_TRVZ_figures=2,band_length_method="Template gradient geometry in each embedded original raster; internal forced ACT link contributes one additional triplet separate from the two count labels. Compare to the publication's printed unit labels. The sum of forced-block values is an apparent graphic length only.",figures=details,main_tables_shortread_genotypes=10,clinical_reconstruction="The deposited fixed-interruption raster and unforced raster are auditable. Individual patient graph BAMs, VCFs and original vector outputs are unavailable.")
    data.update(printed_unit_labels_independently_verified=40,forced_graph_short_normal_totals_matching=8,forced_graph_expanded_apparent_totals_larger_than_published_shortread_calls=8,forced_expanded_apparent_range=[min(a[1]for a in forced),max(a[1]for a in forced)],published_expanded_shortread_range=[min(a[1]for a in observed),max(a[1]for a in observed)],unforced_diploid_matches_to_published_clinical_table=4,main_table_longread_comparators=[57,74],figure_S10_discordant_caption_longread=54)
    (root/'STUDY-FIGURES.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
