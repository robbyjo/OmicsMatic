"""Compare every observed mate with the original archive, and compare package tables with the historical tools."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

def reads(path):
    with subprocess.Popen(['samtools','view',str(path)],stdout=subprocess.PIPE) as p:
        for row in p.stdout:
            fields=row.rstrip(b'\n').split(b'\t')
            flags=int(fields[1]);key=(fields[0],(flags&192))
            attrs={a[:2]:a[3:] for a in fields[11:]}
            yield key,flags,fields,attrs
        if p.wait():raise RuntimeError(str(path))

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def table(path):
    return {k:(flag,fields,attrs) for k,flag,fields,attrs in reads(path)}

def same_records(reference, other):
    expected=table(reference); mismatches=Counter();matched=0
    for k,fl,v,a in reads(other):
        if k not in expected:raise ValueError('Extra or repeated mate')
        f0,v0,a0=expected.pop(k);matched+=1
        mismatches['fields']+=int(v0[:11]!=v[:11])
        mismatches['auxiliary_fields']+=int(a0!=a)
    assert not expected and not any(mismatches.values()),(str(other),mismatches)
    return dict(records=matched,fields_mismatched=mismatches['fields'],auxiliary_fields_mismatched=mismatches['auxiliary_fields'])

def archived(panel, direct):
    # Name-collated paired sources have a provenance-preserving explicit ordering.
    counts=Counter();tag_sizes=Counter();flag_counts=Counter();observed={}
    from itertools import zip_longest
    for group in zip_longest(reads(panel/'archive.name.bam'),reads(panel/'raw.name.bam'),reads(direct/'tagged.bam'),reads(direct/'clipped.bam')):
        assert None not in group
        (k,af,av,aa),(k0,_,rv,ra),(k1,_,tv,ta),(k2,_,cv,ca)=group
        assert k==k0==k1==k2
        counts['records']+=1;observed[k]=bool(af&1024)
        counts['raw_sequences_and_qualities_unchanged_by_detector']+=int(rv[9:11]==tv[9:11])
        fields=(b'as',b'a3',b'ah',b'aa',b'af')
        if any(aa.get(t)!=ta.get(t) for t in fields):counts['source_adapter_annotation_mismatches']+=1
        has_tag=any(t in ta for t in [b'a3',b'as'])
        if has_tag:counts['records_tagged']+=1
        n=max(int(ta.get(t,b'i:0')[2:]) for t in [b'a3',b'as'])
        if has_tag:tag_sizes[str(n)]+=1
        assert n< len(rv[9])
        if n:
            counts['records_trimmed']+=1;counts['bases_trimmed']+=n
            assert ca[b'qs'][2:]==rv[9][-n:] and ca[b'qq'][2:]==rv[10][-n:]
            cig=av[5].decode()
            m=re.match(r'^(\d+)S',cig) if af&16 else re.search(r'(\d+)S$',cig)
            counts['trimmed_records_supported_by_archived_3prime_softclip']+=int(m is not None and int(m.group(1))>=n)
        assert cv[9]==rv[9][:len(rv[9])-n] and cv[10]==rv[10][:len(rv[10])-n]
    assert counts.get('source_adapter_annotation_mismatches',0)==0
    for k,fl,v,a in reads(direct/'marked.bam'):
        if k not in observed:raise ValueError('Unknown or repeated aligned mate')
        archived_mark=observed.pop(k)
        flag_counts[('marked' if archived_mark else 'clear')+'_in_archive__'+('marked' if fl&1024 else 'clear')+'_in_replay']+=1
    assert not observed
    text=(direct/'metrics.txt').read_text()
    lines=text.split('##METRICS\n')[1].splitlines();metrics=dict(zip(lines[0].split('\t'),lines[1].split('\t')))
    return dict(counts=dict(counts),adapter_clip_lengths_among_tagged=dict(tag_sizes),duplicate_flags=dict(flag_counts),original_single_library_metrics=metrics,
                scope='A complete paired subset of the original deposit. Duplicate classifications are compared to a full-lane caller and depend on the available competitors and ordering. A deposited CIGAR soft clip alone is not sufficient to establish adapter trimming.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--panel',required=True,type=Path);p.add_argument('--direct',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    for name in ['original-tagged','original-clipped','native-clipped','original-marked','original-sorted','original-metrics']:p.add_argument('--'+name,type=Path)
    a=p.parse_args();r=dict(status='PASS',study='P056',run='ERR3524874',original_release='2.0.79',panel=json.loads((a.panel/'panel.json').read_bytes()),source_comparison=archived(a.panel,a.direct),package_comparisons={})
    for key,n in [('original_tagged','tagged.bam'),('original_clipped','clipped.bam'),('native_clipped','clipped.bam'),('original_marked','marked.bam'),('original_sorted','with-support.bam')]:
        f=getattr(a,key)
        if f is not None:r['package_comparisons'][key]=same_records(a.direct/n,f)
    if a.original_metrics:
        def scientific_lines(path):
            content=path.read_text()
            return content[content.index('##METRICS'):].strip().splitlines()
        actual=scientific_lines(a.original_metrics);expected=scientific_lines(a.direct/'metrics.txt')
        assert actual==expected
        r['package_comparisons']['original_metrics']=dict(identical_noncommand_lines=len(actual),histogram_present='## HISTOGRAM' in actual)
    a.out.write_text(json.dumps(r,indent=2)+'\n')
