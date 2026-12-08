"""Compare complete, checksum-verified study archives with published downstream counts and read lengths."""
import argparse,collections,concurrent.futures,hashlib,json,re,time
from pathlib import Path
import openpyxl,pysam,requests
def digest(p,method):
    with p.open("rb") as f:return hashlib.file_digest(f,method).hexdigest()
def fetch(url,fp,size,md5):
    if fp.exists() and fp.stat().st_size==size and digest(fp,"md5")==md5:return
    for attempt in range(3):
        temp=fp.with_suffix(".attempt"+str(attempt))
        try:
            with requests.get(url,stream=True,timeout=(12,65)) as response,temp.open("wb") as dest:
                response.raise_for_status()
                for b in response.iter_content(4<<20):dest.write(b)
            assert temp.stat().st_size==size and digest(temp,"md5")==md5
            temp.replace(fp);return
        except (requests.RequestException,AssertionError):time.sleep(2)
    raise RuntimeError("Complete source unavailable or size/checksum differs")
def inspect(entry,out):
    pid,run,url,sz,md5,expected=entry;p=out/(run+".bam");fetch(url,p,sz,md5)
    seen=collections.Counter();lon=collections.Counter()
    with pysam.AlignmentFile(p,"rb",check_sq=False) as bam:
        hdr=bam.text
        for r in bam:
            seen["records"]+=1;seen["paired_records"]+=r.is_paired;seen["unmapped"]+=r.is_unmapped;seen["singletons"]+=not r.is_paired
            if not r.is_paired:seen["singletons_ge30"]+=r.query_length>=30
            seen["primary_nodup_mq25_ge30"]+=not (r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary) and r.query_length>=30 and r.mapping_quality>=25
            lon[r.query_length]+=1
    return dict(paper=pid,run=run,source=url,bytes=sz,archive_md5=md5,sha256=digest(p,"sha256"),counts=dict(seen),length_min=min(lon),length_max=max(lon),
       has_historical_leehom_program="PN:leeHom" in hdr,source_table_unique_ge30_mq25=expected,
       paired_or_singleton_context="Counts apply to deposited records after the reported study processing.")
def table(root):
    ws=openpyxl.load_workbook(root/"P025-tables.xlsx",read_only=True,data_only=True);report=[]
    for w,idx in zip(ws.worksheets[1:5],[5,4,4,5]):
        rows=list(w.values);hdr=[" ".join(str(v).split()) for v in rows[0]]
        assert "sequenced fragments" in hdr[idx] and "merged sequences" in hdr[idx+1] and "30 bp" in hdr[idx+2]
        use=[r for r in rows[1:] if all(isinstance(c,(float,int)) for c in r[idx:idx+3])]
        assert all(r[idx]>=r[idx+1]>=r[idx+2]>=0 for r in use)
        def calc(rr):return dict(rows=len(rr),sequenced=sum(int(x[idx]) for x in rr),merged=sum(int(x[idx+1]) for x in rr),retained_ge30=sum(int(x[idx+2]) for x in rr))
        specimens=[r for r in use if str(r[0]).startswith(("RNI","ZKU"))]
        report.append(dict(sheet=w.title,all_reported_rows=calc(use),named_Ranis_or_ZlatyKun_specimens=calc(specimens),other_rows=len(use)-len(specimens)))
    return report,{str(r[3]):int(r[11]) for r in list(ws.worksheets[1].values)[1:] if r[3] and isinstance(r[11],(int,float))}
def main(root):
    out=root/"whole";out.mkdir(exist_ok=True);sheet,byname=table(root)
    fields="run_accession,submitted_ftp,submitted_bytes,submitted_md5"
    mf=root/"p025-submitted-md5.json"
    if not mf.exists():
        r=requests.get("https://www.ebi.ac.uk/ena/portal/api/filereport",params={"accession":"PRJEB78725","result":"read_run","fields":fields,"format":"json"},timeout=45);r.raise_for_status();mf.write_bytes(r.content)
    selected=[]
    for d in json.loads(mf.read_bytes()):
        for url,size,md5 in zip(d["submitted_ftp"].split(";"),d["submitted_bytes"].split(";"),d["submitted_md5"].split(";")):
            name=url.split("/")[-1];hit=re.fullmatch(r"((?:RNI|ZKU)[0-9]+\.A[0-9]+)\.uniq\.L30MQ25\.bam",name)
            if hit and hit[1] in byname:selected.append(("P025",d["run_accession"],"https://"+url,int(size),md5,byname[hit[1]]))
    entries=sorted(selected,key=lambda r:(r[3],r[1]))[:12]
    assert len(entries)==12
    md5s={l.split()[-1].split("/")[-1][:-4]:l.split()[0] for l in (root/"p071-md5sum.txt").read_text().splitlines()}
    q=[json.loads(p.read_bytes()) for p in (root/"prefixes/P071").glob("*.json")]
    for aligned,number in [(True,3),(False,1)]:
        group=[d for d in q if bool(d["reference_dictionary"])==aligned and d["source"]["content_range"]]
        group.sort(key=lambda d:(int(d["source"]["content_range"].split("/")[-1]),d["run"]))
        for d in group[:number]:
            entries.append(("P071",d["run"],d["source"]["source"],int(d["source"]["content_range"].split("/")[-1]),md5s[d["run"]],None))
    results=[];errors=[]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        jobs={pool.submit(inspect,r,out):r for r in entries}
        for f in concurrent.futures.as_completed(jobs):
            r=jobs[f]
            try:results.append(f.result());print("PASS",r[0],r[1],r[3],flush=True)
            except Exception as ex:errors.append(dict(paper=r[0],run=r[1],reason=type(ex).__name__));print("SKIP",r[0],r[1],type(ex).__name__,flush=True)
    return dict(status="PASS" if not errors else "PARTIAL",P025_tables=sheet,complete_archives=sorted(results,key=lambda r:r["run"]),unavailable=errors)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path);a=p.parse_args();v=main(a.root)
    with a.out.open("x") as o:json.dump(v,o,indent=2);o.write("\n")
