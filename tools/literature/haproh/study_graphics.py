"""Measure the printed Shimao sample chart and Ranis chromosome displays on their original embedded rasters."""
import argparse,csv,io,json,os,re,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from PIL import Image
from study_published import groups,source_image,workbook

def shimao(root):
    arr=source_image(root/"shimao-main.pdf",19,0,(4306,4335))
    k=arr.max(2)<110
    # Two sets of six 100-cM major ticks and one independent horizontal tick per displayed individual.
    resolutions=[(170,2930,820,831,155,31,794,835,1380),(261,4260,2274,2286,245,1481,2246,2290,3050)]
    img=Image.fromarray(arr);colors=np.array([[63,60,116],[152,199,205],[243,208,142],[183,45,44]])
    slots=[];scales=[]
    for panel,(x0,x1,yt,yb,xt,ct,cb,lt,lb) in enumerate(resolutions):
        centers=[int(round(x0+(a+b)/2)) for a,b in groups(k[yt:yb,x0:x1].mean(axis=0)>.50)]
        assert len(centers)==[48,72][panel] and np.ptp(np.diff(centers))<=2
        ticks=groups(k[ct:cb,xt]);assert len(ticks)==6
        at=np.array([ct+(a+b)/2 for a,b in ticks]);slope,zero=np.polyfit(np.arange(500,-1,-100),at,1)
        assert np.max(np.abs(slope*np.arange(500,-1,-100)+zero-at))<1
        scales.append(dict(panel=panel+1,slots=len(centers),printed_tick_px=at.tolist(),px_per_cm=float(-slope)))
        for i,x in enumerate(centers):
            pix=np.median(arr[ct:int(np.ceil(zero))+1,x-5:x+6],axis=1)
            dist=np.sqrt(((pix[:,None]-colors[None,:])**2).sum(axis=2))
            closest=dist.argmin(axis=1)
            fills=[]
            for c in range(4):
                take=(closest==c)&(dist[:,c]<50)
                fills.append(int(take.sum()))
            slots.append(dict(panel=panel+1,ordinal=i+1,x=x,lt=lt,lb=lb,cm=[round(n/-slope,2) for n in fills]))
    assert len(slots)==120
    return slots,scales,img

def ocr(root,slots,img):
    base=root/"ocr-debs/runtime/usr"
    env=dict(os.environ,LD_LIBRARY_PATH=str(base/"lib/x86_64-linux-gnu"),TESSDATA_PREFIX=str(base/"share/tesseract-ocr/5/tessdata"),OMP_THREAD_LIMIT="1")
    def read(slot):
        x,a,b=slot["x"]-18,slot["lt"],slot["lb"]
        src=img.crop((x-27,a,x+28,b)).transpose(Image.Transpose.ROTATE_270);buf=io.BytesIO();src.save(buf,format="PNG")
        proc=subprocess.run([base/"bin/tesseract","stdin","stdout","--psm","7"],input=buf.getvalue(),capture_output=True,check=True,env=env)
        return proc.stdout.decode().strip()
    with ThreadPoolExecutor(max_workers=4) as ex:return list(ex.map(read,slots))

def ranis(root):
    a=source_image(root/"refs/ranis-supp-1.pdf",48,0,(2048,1554))
    gray=np.all(a==234,axis=2)
    # Use teal-dominant pixels for the original cyan segments and their antialiased edge pixels.
    code=a.astype(int);cyan=(code[:,:,1]-code[:,:,0]>62)&(code[:,:,2]-code[:,:,0]>80)
    names=["BachoKiro_BB7_240","BachoKiro_CC7_335","BachoKiro_F6_620","Ranis13.SG","Ranis4","Ranis12_deam","Ranis87","ZlatyKun.SG_new","ZlatyKun_old","UstIshim","Tianyuan"]
    result={}
    for i,name in enumerate(names):
        row,col=divmod(i,3);x0=col*517;x1=x0+515;y0=max(0,row*510-20);y1=min(2048,row*510+510)
        bands=groups(gray[y0:y1,x0:x1].sum(axis=0)>80)
        centers=[x0+(a+b)//2 for a,b in bands if b-a>10];assert len(centers)==11
        split=y0+295 if row==0 else y0+311
        per=[]
        for l,u in [(y0,split),(split,y1)]:
            for x in centers:
                v=(cyan[l:u,x-3:x+4].mean(axis=1)>.5)
                per.append([(l+a,l+b) for a,b in groups(v)])
        result[name]=dict(visible_bands=sum(map(len,per)),per_autosome=[len(r) for r in per])
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path);p.add_argument("--ocr",action="store_true")
    a=p.parse_args();slots,scales,img=shimao(a.root)
    if a.ocr:
        for s,t in zip(slots,ocr(a.root,slots,img)):s["ocr"]=t
    bands=ranis(a.root)
    with a.out.open("x") as f:json.dump(dict(scales=scales,slots=slots,ranis=bands),f,indent=2);f.write("\n")
