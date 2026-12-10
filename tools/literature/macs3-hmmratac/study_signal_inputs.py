import pathlib,urllib.request,hashlib,json,concurrent.futures
d=pathlib.Path('.');files={
 'GSM8506788.hg38.bw':'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8506nnn/GSM8506788/suppl/GSM8506788_RPE_8_15_2024-YY015_S7_hg38_sorted_rmdup.bw',
 'hg19ToHg38.over.chain.gz':'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz'}
def retrieve(item):
 n,u=item;path=d/n
 if not path.exists():urllib.request.urlretrieve(u,path.with_suffix(path.suffix+'.part'));path.with_suffix(path.suffix+'.part').rename(path)
 with path.open('rb') as f:s=hashlib.file_digest(f,'sha256').hexdigest()
 return n,dict(source=u,bytes=path.stat().st_size,sha256=s)
q=dict(concurrent.futures.ThreadPoolExecutor(2).map(retrieve,files.items()));assert {k:(v['bytes'],v['sha256']) for k,v in q.items()}=={
 'GSM8506788.hg38.bw':(1350274232,'bbdff242dc5ebf8500e4d5bedf1a64b87ac6cc5865c49f3596a6cf3273737d0d'),
 'hg19ToHg38.over.chain.gz':(227698,'5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d')}
(d/'signal-sources.json').write_text(json.dumps(q,indent=2)+'\n')
