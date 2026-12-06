"""Compare complete LOVD3 variant projections with an independent reader of official build-30 regression files."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

VERSION='759f5cdcd962325149f2ce7274f4a59897693e2a'
SOURCES={
    'AdminTestSuiteResult.txt':'fe81d2ab915db6620f0e8497a4be4f7c61e224eab5640a4e77098936654adf67',
    'ImportInsert.txt':'d0722d8e89dbcb4393d6590e884b0e0cdbdba6036bf6e028549bb40f6821bd3e',
    'ImportUpdate.txt':'3eb7bb1ea8feed124cf5cdeb57556e128bc1b4b4d3198d26c0423e831349a492',
    'LOVD2_conversion/result_output.txt':'e0f468f178e832b46164145b497888ca613ff15a8b67a1967f6f289f60b9066d',
}
USED=['Variants_On_Genome','Variants_On_Transcripts','Transcripts']
COLS=('row join_status record_id dbid chromosome assembly position_g_start position_g_end type allele_code hgvs_g '
      'genome_effectid genome_effect_reported genome_effect_concluded genome_assertion vot_record_id transcript_id gene '
      'transcript_ncbi transcript_ensembl hgvs_c hgvs_r hgvs_p transcript_effectid transcript_effect_reported '
      'transcript_effect_concluded transcript_assertion genome_source_line transcript_variant_source_line').split()


def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def fields(line):
    escapes={'n':'\n','r':'\r','t':'\t','0':'\0'}
    for field in line.split('\t'):
        if field.startswith('"') and field.endswith('"'):field=field[1:-1]
        yield re.sub(r'\\(.)',lambda m:escapes.get(m[1],m[1]),field)


def source(path):
    sections={}
    sec=''
    headers={}
    for n,line in enumerate(path.read_text(encoding='utf-8-sig').splitlines(),1):
        title=re.fullmatch(r'## (\w+) ## Do not remove or alter this header ##',line)
        if title:
            sec=title.group(1)
            if sec in USED:sections[sec]=[]
        elif sec in USED and line and not line.startswith('#'):
            data=list(fields(line))
            if sec not in headers:
                assert all(x.startswith('{{') and x.endswith('}}') for x in data)
                headers[sec]=[x[2:-2] for x in data]
            else:
                row=collections.defaultdict(str,zip(headers[sec],data))
                row['source_line']=str(n)
                sections[sec].append(row)
    return sections


def expected(sections):
    gs,vs,ts=(sections.get(k,[]) for k in USED)
    tx={int(t['id']):t for t in ts}
    genome={int(g['id']):g for g in gs}
    keys=list(dict.fromkeys([*genome,*(int(v['id']) for v in vs)]))
    none=collections.defaultdict(str)
    rows=[]
    for key in keys:
        g=genome.get(key,none)
        for v in [v for v in vs if int(v['id'])==key] or [none]:
            t=tx.get(int(v['transcriptid']),none) if v is not none else none
            status='missing_genome' if g is none else 'genome_only' if v is none else 'missing_transcript' if t is none else 'joined'
            eg,et=g['effectid'],v['effectid']
            rows.append(dict(zip(COLS,[str(len(rows)+1),status,g['id'] or v['id'],g['VariantOnGenome/DBID'],g['chromosome'],'',
                g['position_g_start'],g['position_g_end'],g['type'],g['allele'],g['VariantOnGenome/DNA'],eg,eg[:1],eg[1:2],'',
                v['id'],v['transcriptid'],t['geneid'],t['id_ncbi'],t['id_ensembl'],v['VariantOnTranscript/DNA'],v['VariantOnTranscript/RNA'],
                v['VariantOnTranscript/Protein'],et,et[:1],et[1:2],'',g['source_line'],v['source_line']],strict=True)))
    return rows


def compare(jar,source_path,stage):
    raw=source(source_path)
    projected=expected(raw)
    qpath=stage.with_suffix('.tsv')
    queries=[]
    seen=set()
    for v in projected:
        for kind,key,tx,chrom in [('record_id',v['record_id'],'',''),('dbid',v['dbid'],'',''),
                                  ('hgvs_c',v['hgvs_c'],v['transcript_ncbi'],''),('hgvs_g',v['hgvs_g'],'',v['chromosome'])]:
            q=(kind,key,tx,chrom)
            if key and (kind!='hgvs_c' or tx) and (kind!='hgvs_g' or chrom) and q not in seen:queries.append(q);seen.add(q)
    queries.append(('dbid','__no_such_source_dbid__','',''))
    with qpath.open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['query_id','namespace','value','transcript','chromosome'])
        for i,q in enumerate(queries):writer.writerow([str(i),*q])
    subprocess.run(['java','-jar',str(jar),'lovd','variants','--export',str(source_path),'--queries',str(qpath),'--out',str(stage)],check=True)
    with (stage/'variants.tsv').open(newline='') as f:
        native=csv.DictReader(f,delimiter='\t')
        assert native.fieldnames==COLS and list(native)==projected
    by_query=collections.defaultdict(list)
    with (stage/'matches.tsv').open(newline='') as f:
        for x in csv.DictReader(f,delimiter='\t'):by_query[int(x['query_id'])].append(x)
    assert list(by_query)==list(range(len(queries)))
    counts=collections.Counter()
    for i,(kind,key,tx,chrom) in enumerate(queries):
        hits=[v for v in projected if (int(v[kind])==int(key) if kind=='record_id' else v[kind]==key)
              and (not tx or tx in (v['transcript_ncbi'],v['transcript_ensembl'])) and (not chrom or v['chromosome']==chrom)]
        status='missing' if not hits else 'unique' if len(hits)==1 else 'multiple'
        output=by_query[i]
        assert [x['variant_row'] for x in output]==[x['row'] for x in hits] or (not hits and [x['variant_row'] for x in output]==[''])
        assert all(x['status']==status and int(x['match_count'])==len(hits) for x in output)
        counts[status]+=1
    return dict(source_rows={k:len(v) for k,v in raw.items()},source_sha256=digest(source_path),joined_output_rows=len(projected),
                compared_fields=len(COLS)*len(projected),all_source_rows_and_fields_equal=True,query_paths=len(queries),
                independent_query_counts=counts,all_ordered_query_hits_and_misses_equal=True,
                join_status_counts=collections.Counter(v['join_status'] for v in projected))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir',type=Path,required=True,help='Original tests/test_data_files')
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--receipt',type=Path,required=True)
    args=parser.parse_args();args.work.mkdir(parents=True,exist_ok=False)
    cases={}
    for name,sha in SOURCES.items():
        path=args.source_dir/name;assert digest(path)==sha,name
        cases[name]=compare(args.jar,path,args.work/path.stem)
    args.receipt.write_text(json.dumps(dict(status='PASS',source_commit=VERSION,jar_sha256=digest(args.jar),cases=cases,
        scope='Original public software fixtures, including a historical conversion with missing transcript definitions. Paper-derived patient-independent variant tables are qualified separately.'),indent=2)+'\n')
