"""Compare public paper scores with original VEST values, and a packaged run with its original SQLite result."""
import argparse
import collections
import csv
import gzip
import json
from pathlib import Path
import sqlite3

def rows(path, compressed=False):
    opener = gzip.open if compressed else open
    with opener(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def source(path):
    db=sqlite3.connect(path.resolve().as_uri()+"?mode=ro",uri=True)
    db.row_factory=sqlite3.Row
    sql="""select distinct m.base__tags as tag, original_input__chrom as chrom, original_input__pos as pos,
        original_input__ref_base as ref, original_input__alt_base as alt,
        base__chrom as hg38chrom,base__pos as hg38pos,base__ref_base as hg38ref,base__alt_base as hg38alt,
        base__transcript,vest__transcript,vest__score,vest__pval,vest__bp4_benign,vest__pp3_pathogenic,vest__all
        from mapping m join variant v using (base__uid)"""
    try:
        return {r["tag"]:dict(r) for r in db.execute(sql)}
    finally:
        db.close()

def key(r):
    return str(r['chrom']).removeprefix('chr'),int(r['pos']),r['ref'],r['alt']

def key_source(row):
    return (row['hg38chrom'].removeprefix('chr'),row['hg38pos'],row['hg38ref'],row['hg38alt'])

def txs(row):
    return json.loads(row['vest__all']) if row['vest__all'] else []

def summarize(root, runtime):
    import twobitreader
    genome=twobitreader.TwoBitFile(str(runtime/'modules/wgs/hg38wgs/data/hg38.2bit'))
    report={'source':{},'P103':collections.Counter(),'P174':collections.Counter(),
            'dbNSFP4.7a':collections.Counter(),'upstream_2018_key':collections.Counter()}
    inputs={}
    for case in ('P103','P174','panel','official'):
        data=source(root/f'direct-{case}/result.sqlite')
        inputs[case]=data
        checked=sum(genome[r['hg38chrom']][r['hg38pos']-1:r['hg38pos']].upper()==r['hg38ref'] for r in data.values())
        report['source'][case]={'alleles':len(data),'scored':sum(r['vest__score'] is not None for r in data.values()),
              'transcript_scores':sum(len(txs(r)) for r in data.values()),'mapped_ref_agrees_with_GRCh38':checked}
    study=collections.defaultdict(set)
    for row in rows(root/'refs/P103-allele-scores.tsv'):
        score=row['score'].strip()
        if score and score not in ('NA','.','nan'):
            study[key(row)].add(round(float(score),10))
        else:
            study[key(row)]
    stats=report['P103']
    for i, published in enumerate(study.values(),1):
        hit=inputs['P103'].get('V'+str(i))
        values={r[1] for r in txs(hit)} if hit else set()
        maximum=hit['vest__score'] if hit else None
        stats['original_unmapped_or_rejected']+=int(hit is None)
        stats['unique_alleles']+=1
        if published:
            stats['published_scored_alleles']+=1
            stats['published_distinct_scores']+=len(published)
            stats['distinct_published_allele_scores_found_in_original_transcripts']+=len(published&values)
            stats['distinct_published_allele_scores_equal_original_maximum']+=sum(x==maximum for x in published)
            stats['all_published_scores_found_in_original_transcripts']+=int(published<=values)
            stats['some_published_score_found_in_original_transcripts']+=int(bool(published&values))
            stats['multiple_distinct_published_scores']+=int(len(published)>1)
        else:
            stats['no_published_score']+=1
            stats['published_missing_with_original_score']+=int(maximum is not None)
    for row in rows(root/'refs/P174.tsv'):
        hit=next(r for r in inputs['P174'].values() if key_source(r)==key(row))
        tx=row['transcript'].split('.')[0];observed=float(row['score'])
        relevant=[r for r in txs(hit) if r[0].split('.')[0]==tx]
        stats=report['P174']
        stats['published_alleles']+=1
        stats['specified_transcript_present']+=int(bool(relevant))
        stats['published_score_equals_specified_transcript']+=int(any(abs(r[1]-observed)<1e-10 for r in relevant))
        stats['published_score_equals_original_maximum']+=int(abs(hit['vest__score']-observed)<1e-10)
    panel={key_source(r):r for r in inputs['panel'].values()}
    for row in rows(root/'refs/source-panel.tsv.gz',True):
        hit=panel[(row['#chr'],int(row['pos(1-based)']),row['ref'],row['alt'])]
        tx=row['Ensembl_transcriptid'].split(';'); scores=row['VEST4_score'].split(';')
        if len(tx)!=len(scores):raise ValueError('dbNSFP transcript-vector length mismatch')
        measured=[(t.split('.')[0],float(v)) for t,v in zip(tx,scores) if t!='.' and v not in ('','.')]
        lookup=collections.defaultdict(set)
        for t,v,*_ in txs(hit):
            lookup[t.split('.')[0]].add(v)
        stats=report['dbNSFP4.7a'];stats['variant_records']+=1
        if measured:
            stats['compared_variant_maxima']+=1
            stats['equal_variant_maxima']+=int(max(v for t,v in measured)==hit['vest__score'])
        for t,v in measured:
            stats['dbNSFP_transcript_scores']+=1
            stats['transcript_id_present_in_original']+=int(t in lookup)
            stats['same_transcript_score']+=int(v in lookup[t])
    official={key_source(r):r for r in inputs['official'].values()}
    with (runtime/'modules/annotators/vest/test/key').open(newline='') as stream:
        raw=csv.reader(stream,delimiter='\t')
        next(r for r in raw if r and r[0]=='UID')
        for row in raw:
            if not row or not row[0].isdigit():continue
            stats=report['upstream_2018_key'];stats['reference_rows']+=1
            hit=official.get((row[1].removeprefix('chr'),int(row[2]),row[3],row[4]))
            if not hit:
                stats['outside_SNV_scope']+=1
                if row[9] not in ('','NA','.'): stats['out_of_scope_historical_scores']+=1
                continue
            if row[9] not in ('','NA','.'):
                stats['published_maxima']+=1
                if hit['vest__score']==float(row[9]):
                    stats['equal_maxima']+=1
                if hit['vest__pval']==float(row[10]):
                    stats['equal_pvalues']+=1
                if hit['vest__transcript']==row[8]:
                    stats['equal_selected_transcript_id_version']+=1
            elif hit['vest__score'] is None:
                stats['jointly_unscored']+=1
    unmodified=source(root/'direct-official-unmodified/result.sqlite')
    report['upstream_unmodified_job']={'total_records':len(unmodified),'scored':sum(r['vest__score'] is not None for r in unmodified.values())}
    full={(r['hg38chrom'].removeprefix('chr'),r['hg38pos'],r['hg38ref'],r['hg38alt']):r for r in unmodified.values()}
    states=collections.Counter()
    with (runtime/'modules/annotators/vest/test/key').open(newline='') as stream:
        raw=csv.reader(stream,delimiter='\t')
        next(r for r in raw if r and r[0]=='UID')
        for r in raw:
            if not r or not r[0].isdigit():continue
            result=full[(r[1].removeprefix('chr'),int(r[2]),r[3],r[4])]
            if r[9] in ('','NA','.'):
                states['matching_missing']+=int(result['vest__score'] is None)
            else:
                states['matching_score_pvalue_and_selected_transcript']+=int(float(r[9])==result['vest__score'] and float(r[10])==result['vest__pval'] and r[8]==result['vest__transcript'])
    report['upstream_unmodified_job'].update(states)
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workspace',type=Path);p.add_argument('runtime',type=Path);p.add_argument('output',type=Path)
    args=p.parse_args()
    result=summarize(args.workspace,args.runtime)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result,sort_keys=True))
