"""Compare all ordered native scores with released source tables and the P154 author software fixture."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HEADER='id chrom pos source_ref source_alt allele_status strand rbp cell_line model source_feature ref_score alt_score signed_delta abs_delta score_status assembly genome_ref cohort source_sheet source_row'.split()


def file_sha(p):
    digest=hashlib.sha256()
    with p.open('rb') as stream:
        while chunk:=stream.read(1<<20):digest.update(chunk)
    return digest.hexdigest()


def start(jar,source,workspace,name,extra=()):
    out=workspace/name
    subprocess.run(['java','-Xmx1800m','-jar',str(jar),'deepripe','scores','--scores',str(source),*extra,'--out',str(out)],check=True)
    return out/'scores.tsv'


class Table:
    def __init__(self,path):
        self.handle=path.open(newline='')
        self.reader=csv.reader(self.handle,delimiter='\t')
        assert next(self.reader)==HEADER
        self.rows=self.present=self.missing=self.encoded=self.equal_alleles=0

    def check(self,key,ref,alt,d,context=None):
        r=next(self.reader)
        if r[:11]!=key:raise ValueError(('Identity mismatch',self.rows,r[:11],key))
        assert r[16:]==(context or ['']*5)
        expected=(ref,alt,d,abs(d) if d is not None else None)
        for text,val in zip(r[11:15],expected):
            if val is None or math.isnan(val):
                if text!='':raise ValueError(('Missing score',self.rows,text))
            elif not text or float(text)!=val:
                raise ValueError(('Source score mismatch',self.rows,text,val))
        available=d is not None and not math.isnan(d)
        assert r[15]==('present' if available else 'missing')
        self.present+=int(available);self.missing+=int(not available)
        self.encoded+=int(r[5]=='encoded_indel');self.equal_alleles+=int(r[5]=='source_ref_equals_alt')
        self.rows+=1

    def finish(self):
        assert next(self.reader,None) is None
        self.handle.close()
        return dict(score_observations=self.rows,present=self.present,missing=self.missing,
                    encoded_indel_observations=self.encoded,identical_source_allele_observations=self.equal_alleles,
                    all_ordered_identifiers_and_source_channels_equal=True,all_raw_signed_and_absolute_scores_equal=True)


def hdf_cases(jar,refs,out):
    import h5py
    import numpy as np
    records={}
    for strand in ('plus','minus'):
        data=refs/(strand+'_scores.h5');vid=refs/(strand+'_vid.txt.gz')
        with h5py.File(data) as f:
            labels=list(f['labels'].asstr()[:]);ref=f['refscore'][:];d=f['diffscore'][:]
        assert ref.shape==d.shape and ref.dtype==d.dtype==np.float16 and d.shape[1]==len(labels)==201
        ids=gzip.open(vid,'rt').read().splitlines();assert len(ids)==d.shape[0]
        source_fields=[]
        for lab in labels:
            if lab.endswith('_hepg2'):source_fields.append((lab[:-6],'HepG2','eclip_hg2',lab))
            elif lab.endswith('_k562'):source_fields.append((lab[:-5],'K562','eclip_k5',lab))
            else:source_fields.append((lab,'HEK293','parclip',lab))
        dest=start(jar,data,out,strand,('--variant-ids',str(vid)))
        target=Table(dest);sign='+' if strand=='plus' else '-'
        for i,name in enumerate(ids):
            chrom,pos,a,b=name.split(':');encoded=a in ('I','D') and b.isdigit()
            prefix=[name,chrom,pos,'' if encoded else a,'' if encoded else b,'encoded_indel' if encoded else ('source_ref_equals_alt' if a==b else 'source_alleles'),sign]
            for j,feat in enumerate(source_fields):
                target.check(prefix+list(feat),float(ref[i,j]),None,float(d[i,j]))
        stats=target.finish()
        max_abs=np.max(np.abs(d),axis=1)
        stats.update(variants=len(ids),channels=len(labels),source_dtype='float16',source_has_altscore=False,
                     released_rows_with_any_abs_delta_at_least_0_25=int(np.count_nonzero(max_abs>=.25)),
                     smallest_any_channel_max_abs_delta=float(max_abs.min()),source_sha256=file_sha(data),ids_sha256=file_sha(vid))
        records[strand]=stats
        if strand=='plus':
            dest=start(jar,data,out,'threshold-and-single-channel',('--variant-ids',str(vid),'--min-variant-max-abs','0.5','--rbp','QKI','--model','eclip_hg2'))
            target=Table(dest);j=labels.index('QKI_hepg2');eligible=np.flatnonzero(max_abs>=.5)
            for i in eligible:
                name=ids[i];chrom,pos,a,b=name.split(':');e=a in ('I','D') and b.isdigit()
                target.check([name,chrom,pos,'' if e else a,'' if e else b,'encoded_indel' if e else 'source_alleles',sign,*source_fields[j]],float(ref[i,j]),None,float(d[i,j]))
            stats=target.finish();stats.update(rows_selected_by_all_source_channels=len(eligible),selected_qki_rows_below_threshold=int(np.sum(abs(d[eligible,j])<.5)))
            records['threshold_before_channel_selection']=stats
    return records


def raw_cases(jar,refs,out):
    result={}
    for tag,family,cell in [('hg2','eclip_hg2','HepG2'),('k5','eclip_k5','K562')]:
        path=refs/('test_'+tag+'_deepripe.csv.gz')
        table=Table(start(jar,path,out,'raw-'+tag,('--model',family)))
        with gzip.open(path,'rt') as f:
            data=csv.DictReader(f);cols=data.fieldnames[5:];n=0
            for row in data:
                prefix=[row['Uploaded_variant'],row['chr'],row['pos'],row['ref'],row['alt'],
                        'source_ref_equals_alt' if row['ref']==row['alt'] else 'source_alleles','']
                for k in cols:table.check(prefix+[k,cell,family,k],None,None,float(row[k]) if row[k] else None)
                n+=1
        result[tag]=dict(table.finish(),variant_rows=n,channels=len(cols),source_sha256=file_sha(path))
    return result


def parquet_case(jar,path,out):
    import pyarrow.parquet as pq
    dataset=pq.ParquetFile(path)
    names=[n for n in dataset.schema_arrow.names if n.startswith('DeepRipe_plus_')]
    features=[]
    for n in names:
        _,_,rbp,model=n.split('_',3)
        cell,family={'lip_hg2':('HepG2','eclip_hg2'),'clip_k5':('K562','eclip_k5'),'parclip':('HEK293','parclip')}[model]
        features.append([rbp,cell,family,n])
    table=Table(start(jar,path,out,'author-parquet'))
    for batch in dataset.iter_batches(columns=['id','chrom','pos','ref','alt']+names,batch_size=8192):
        cols=batch.to_pydict()
        for i in range(batch.num_rows):
            a,b=cols['ref'][i],cols['alt'][i]
            prefix=[str(cols['id'][i]),cols['chrom'][i],str(cols['pos'][i]),a,b,'source_ref_equals_alt' if a==b else 'source_alleles','+']
            for f in features:table.check(prefix+f,None,None,cols[f[-1]][i])
    return dict(author_parquet=dict(table.finish(),variant_rows=dataset.metadata.num_rows,channels=len(names),source_sha256=file_sha(path),
                                  scope='The author-provided quick-start example is randomly generated. This comparison checks transport and feature semantics.'))


def paper_cases(jar,book,out):
    ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    results={}
    with ZipFile(book) as z:
        strings=[''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for cohort,num in [('CMC',2),('BGVEX',3)]:
            source=out/(cohort+'.tsv')
            with source.open('w',newline='') as dst:
                w=csv.writer(dst,delimiter='\t',lineterminator='\n')
                for _,r in ET.iterparse(z.open('xl/worksheets/sheet'+str(num)+'.xml')):
                    if r.tag==ns+'row':
                        w.writerow([strings[int(t.find(ns+'v').text)] if t.get('t')=='s' else t.find(ns+'v').text for t in r.findall(ns+'c')]);r.clear()
            native=Table(start(jar,source,out,'paper-'+cohort))
            with source.open() as f:
                labels=Counter()
                for row in csv.DictReader(f,delimiter='\t'):
                    v=row['Variant'];words=v.split('_')
                    a,b=words[-2].split('/');sign=words[-1];lab=row['Model'];cell=lab.split('_')[1]
                    family='eclip_hg2' if cell=='HepG2' else 'eclip_k5';assert cell in ('HepG2','K562')
                    ref=float(row['Ref_score']);alt=float(row['Alt_Score'])
                    assert words[1]==words[2]
                    native.check([v,words[0],words[1],a,b,'source_labelled_alleles',sign,row['RBP'],cell,family,lab],ref,alt,alt-ref)
                    labels[lab]+=1
            results[cohort]=dict(native.finish(),source_sheet=cohort+'_DeepRiPE_RBPs',model_source_counts=dict(labels),workbook_sha256=file_sha(book))
    return results


def assay_model(label):
    key=label.lower()
    if 'k562' in key:return 'K562','eclip_k5'
    if 'hepg2' in key:return 'HepG2','eclip_hg2'
    assert 'parclip' in key
    return 'HEK293','parclip'


def predictions(jar,path,out):
    result=Table(start(jar,path,out,'chained-predictions'))
    same=second=0
    with path.open() as f:
        for v in csv.DictReader(f,delimiter='\t'):
            first,alt=v['reported_allele1'],v['reported_allele2']
            cell,family=assay_model(v['model'])
            result.check([v['id'],v['chromosome'],v['position'],first,alt,'source_labelled_alleles',v['strand'],v['RBP'],cell,family,v['model']],
                         float(v['ref_score']),float(v['alt_score']),float(v['delta']),[v['assembly'],v['genome_ref'],'','',''])
            same+=v['genome_ref']==first;second+=v['genome_ref']==alt
    return dict(predictions=dict(result.finish(),source_ref_matches_first_reported=same,source_ref_matches_second_reported=second,
                                 source_prediction_sha256=file_sha(path)))


def workbook_chain(jar,path,out):
    book_out=out/'source-workbook'
    subprocess.run(['java','-jar',str(jar),'deepripe','study-workbook','--workbook',str(path),'--out',str(book_out)],check=True)
    source=book_out/'study-scores.tsv'
    result=Table(start(jar,source,out,'chained-study'))
    with source.open() as f:
        for v in csv.DictReader(f,delimiter='\t'):
            cell,family=assay_model(v['model'])
            result.check([v['variant'],v['chromosome'],v['start'],v['first_reported_allele'],v['second_reported_allele'],'source_labelled_alleles',
                          v['strand'],v['rbp'],cell,family,v['model']],float(v['reported_ref_score']),float(v['reported_alt_score']),
                         float(v['alt_minus_ref_score']),['','',v['cohort'],v['source_sheet'],v['source_row']])
    return dict(workbook_chain=dict(result.finish(),source_workbook_sha256=file_sha(path),source_export_sha256=file_sha(source)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=['hdf','raw','paper','parquet','predictions','study-chain'],required=True);p.add_argument('--input',type=Path,required=True)
    p.add_argument('--jar',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--receipt',type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    fn={'hdf':hdf_cases,'raw':raw_cases,'paper':paper_cases,'parquet':parquet_case,'predictions':predictions,'study-chain':workbook_chain}[a.case]
    result=fn(a.jar,a.input,a.out)
    a.receipt.write_text(json.dumps(dict(status='PASS',case=a.case,jar_sha256=file_sha(a.jar),comparisons=result),indent=2)+'\n')
