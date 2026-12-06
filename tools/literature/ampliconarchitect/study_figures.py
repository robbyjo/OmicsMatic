"""Identify the original plots in P011 Figure 5 and check P042 Figure 4c's printed ecDNA fractions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

import cv2
import fitz
import numpy as np

from study_prepare import PANELS


def compare_images(refs, prepared):
    path=refs/'P011-main.pdf'
    assert sha256(path.read_bytes()).hexdigest()=='145425effbb38271d1fc272c4093ec766882f987ff4029a2118fe525dab5c684'
    doc=fitz.open(path)
    pg=doc[8]
    images=sorted([x for x in pg.get_images() if pg.get_image_rects(x[0])[0].y0>500],
                  key=lambda x:pg.get_image_rects(x[0])[0].x0)
    assert len(images)==2
    cv2.setNumThreads(2)
    sift=cv2.SIFT_create(nfeatures=1700)
    def features(gray):
        scale=1100/max(gray.shape)
        reduced=cv2.resize(gray,None,fx=scale,fy=scale,interpolation=cv2.INTER_AREA)
        return sift.detectAndCompute(reduced,None)
    targets=[]
    for img in images:
        pm=fitz.Pixmap(fitz.Pixmap(doc,img[0]),fitz.Pixmap(doc,img[1]))
        vals=np.frombuffer(pm.samples,np.uint8).reshape(pm.height,pm.width,pm.n).astype(np.uint16)
        white=np.minimum(vals[:,:,:3]+255-vals[:,:,3:],255).astype('uint8')
        targets.append(features(cv2.cvtColor(white,cv2.COLOR_RGB2GRAY)))
    scores=[[],[]]
    for file in sorted((prepared/'candidate-plots').glob('*.png')):
        points,descr=features(cv2.imread(str(file),cv2.IMREAD_GRAYSCALE))
        for idx,(target,tdesc) in enumerate(targets):
            matches=cv2.BFMatcher().knnMatch(descr,tdesc,k=2)
            good=[a for a,b in matches if a.distance<0.76*b.distance]
            if len(good)<4:continue
            x=np.float32([points[t.queryIdx].pt for t in good])
            y=np.float32([target[t.trainIdx].pt for t in good])
            cv2.setRNGSeed(0)
            trans,mask=cv2.estimateAffine2D(x,y,method=cv2.RANSAC,ransacReprojThreshold=3,maxIters=3500)
            if trans is None:continue
            ok=mask[:,0].astype(bool)
            error=np.linalg.norm(x[ok]@trans[:,:2].T+trans[:,2]-y[ok],axis=1)
            scores[idx].append((int(ok.sum()),file.stem,float(np.median(error))))
    result={}
    for k,items in zip(PANELS,scores):
        items.sort(reverse=True)
        assert items[0][1]==PANELS[k] and items[0][0]>items[1][0]
        source=fitz.open(prepared/'paper-amplicons'/(PANELS[k]+'.pdf'))
        words=[w[4] for w in source[0].get_text('words')]
        expected=['KAT6A','RUNX1T1','MYC','PVT1','chr8','140','30'] if k=='h' else ['MYCN','chr2','8000','350']
        assert all(s in words for s in expected)
        result[k]=dict(published_page=9,source_plot_found=True,candidate_images_tested=len(items),
                       source_plot_matching_inliers=items[0][0],runner_up_inliers=items[1][0],
                       median_affine_residual_px=items[0][2],comparison_long_axis_px=1100,
                       confirmed_source_labels=expected)
    return result


def breast_figure(refs):
    path=refs/'P042-main.pdf'
    assert sha256(path.read_bytes()).hexdigest()=='03e7ac21091bd18621cc0c3efef8eb4b85787fc9a3b8ed9f9cc1b3b8a3540d3b'
    pg=fitz.open(path)[6]
    blocks=pg.get_text('blocks')
    polygons=[s for s in pg.get_drawings() if s['type']=='f' and s['fill'] is not None]
    # The red legend swatch is adjacent to the ecDNA label. Use that exact vector fill.
    color=next(x['fill'] for x in polygons if abs(x['rect'].x0-324.02)<0.02 and abs(x['rect'].y0-177.47)<0.02)
    quadrants=[('ERBB2',270,350,55,112,121,255),('FGFR1',330,400,55,112,52,107),
               ('ZNF703',270,354,112,166,64,124),('CCND1',330,400,110,166,45,108)]
    results={}
    for gene,x0,x1,y0,y1,count,total in quadrants:
        xcenter=313 if gene in ['ERBB2','ZNF703'] else 372
        yc=87 if gene in ['ERBB2','FGFR1'] else 138
        # The figure labels are independently verified against vector wedge areas.
        fields=' '.join(b[4] for b in blocks if x0<(b[0]+b[2])/2<x1 and y0<(b[1]+b[3])/2<y1)
        assert gene in fields and re.search(r'n\s*=\s*'+str(total)+r'\b',fields)
        assert re.search(r'\b'+str(count)+r'\s*\(\s*'+re.escape(f'{100*count/total:.1f}')+'%',fields)
        wedges=[x for x in polygons if (x['rect']&fitz.Rect(xcenter-20,yc-19,xcenter+20,yc+19))==x['rect']
                and x['rect'].width>2 and x['rect'].height>1 and len(x['items'])>20]
        areas=[]
        for poly in wedges:
            assert all(v[0]=='l' for v in poly['items'])
            area=abs(sum((b.x*c.y-b.y*c.x)/2 for _,b,c in poly['items']))
            areas.append((poly['fill'],area))
        colored=sum(a for fill,a in areas if fill==color)
        assert colored>0 and sum(a for _,a in areas)>colored
        fraction=colored/sum(a for _,a in areas)
        assert abs(fraction-count/total)<0.005
        results[gene]=dict(printed_ecDNA=count,printed_total=total,
                           printed_percent=round(100*count/total,1),vector_wedge_fraction=fraction)
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['refs','prepared','out']:p.add_argument('--'+n,required=True,type=Path)
    a=p.parse_args()
    result=dict(P011=compare_images(a.refs,a.prepared),P042=breast_figure(a.refs))
    with a.out.open('x') as out:out.write(json.dumps(result,indent=2)+'\n')
