"""Retrieve only canonical coding-interval SNPs for the public benchmarks into a new directory."""
import json, subprocess, urllib.request, hashlib
from pathlib import Path
root=Path.cwd()
if any(root.iterdir()):
    raise SystemExit("Run in an empty reference directory")
output={}
for gene,chrom in [('MSH6',2),('TTN',2),('GNAS',20)]:
 u='https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/'+gene+'?expand=1;content-type=application/json'
 with urllib.request.urlopen(u,timeout=40) as response: obj=json.load(response)
 assert obj['assembly_name']=='GRCh37' and obj['seq_region_name']==str(chrom)
 canonical=obj['canonical_transcript'].split('.')[0]
 tr=next(t for t in obj['Transcript'] if t['id']==canonical)
 cds=tr['Translation']; start,end=cds['start'],cds['end']
 intervals=sorted([(max(start,e['start']),min(end,e['end'])) for e in tr['Exon'] if max(start,e['start'])<=min(end,e['end'])])
 assert intervals and all(a[1]<b[0] for a,b in zip(intervals,intervals[1:]))
 bed=gene+'.bed';Path(bed).write_text(''.join('%d\t%d\t%d\n'%(chrom,l-1,r) for l,r in intervals))
 v='https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr%d.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz'%chrom
 req=urllib.request.Request(v,method='HEAD')
 with urllib.request.urlopen(req,timeout=30) as response:etag=response.headers['ETag']
 args=['bcftools','view','--no-version','-r','%d:%d-%d'%(chrom,start,end),'-T',bed,'-m2','-M2','-v','snps','-f','PASS','-Oz','-o',gene+'.vcf.gz',v]
 subprocess.run(args,check=True,timeout=300)
 subprocess.run(['bcftools','index','-t',gene+'.vcf.gz'],check=True)
 count=int(subprocess.check_output(['bcftools','index','-n',gene+'.vcf.gz']))
 assert count>0
 buf=(root/(gene+'.vcf.gz')).read_bytes()
 output[gene]=dict(gene_id=obj['id'],transcript=canonical,assembly='GRCh37',chr=chrom,cds_start=start,cds_end=end,cds_intervals=len(intervals),variants=count,
      region_source=u,vcf_source=v,vcf_source_etag=etag,sha256=hashlib.sha256(buf).hexdigest(),bytes=len(buf),bed_sha256=hashlib.sha256(Path(bed).read_bytes()).hexdigest())
 (root/'gene-sources.json').write_text(json.dumps(output,indent=2)+'\n')
 print(gene,count,flush=True)
