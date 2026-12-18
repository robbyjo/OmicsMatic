"""Validate Java P247 aggregation against the authors' release. Run in an isolated scratch directory.

Uses only Python's standard library, the supplied JAR and three pinned public downloads.
The scratch directory holds participant data and must be removed privately after verification.
Only aggregate checks and file fingerprints belong in the report.
"""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal, getcontext
import gzip
import hashlib
import io
import json
from pathlib import Path
import statistics
import subprocess
import tarfile
import tempfile
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

DATA = 'locityper-benchmarking.tar.gz'
CODE = 'locityper-bench-v0.18.0.tar.gz'
TABLE = '41588_2025_2362_MOESM4_ESM.xlsx'
SOURCE = 'varcall-v0.15.1.csv.gz'
LOCI = 'CMRG_loci.txt'
PIN = {
    DATA: ('https://zenodo.org/api/records/14861498/files/'+DATA+'/content',14709179,
           'fd0e8ab023d8173c1cacf7627f07f7cacc62bcea5a2ab5f171d096bcc090312f'),
    CODE: ('https://zenodo.org/api/records/14861388/files/'+CODE+'/content',23658,
           '477f258bcda8afdc6e568cb86fcb701cf4c8f5211b8ced53dbdd0cd9cf7e3d50'),
    TABLE: ('https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/'+TABLE,80576,
            '9d3c08f3589078bf862fc7c7d1ab894de3f9f15c15df9c71e476a8fd2a0728d8')
}
MEMBERS = {
    SOURCE: (DATA,'locityper-benchmarking/'+SOURCE,
             '69a65a58576faf93c526d4c148263abf8e0617c5e40f6acd79bbb2fd48a204f0'),
    'common.r': (CODE,'locityper-bench-0.18.0/plots/common.r',
                 'f94ef949fc63b97bdafc46c479c16f530e8e556408530a095934470c05335b57'),
    'varcall.r': (CODE,'locityper-bench-0.18.0/plots/varcall.r',
                  'b1969ba162cdc055d814384bec73806b156db1e39bb85c4e4c0cb8fc0e869888'),
    'README.md': (CODE,'locityper-bench-0.18.0/README.md',
                  '363f616250840f94fe062c7f01b57763c3d20be7869b536616aea540992b1f02')
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_or_save(file,sha,load):
    assert not file.is_symlink() and file.resolve()==file
    if file.exists():
        data = file.read_bytes()
        assert digest(data)==sha, file.name
    else:
        data = load()
        assert digest(data)==sha, file.name
        with file.open('xb') as handle:
            handle.write(data)
    return data


def download(url,size):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url,headers={'User-Agent':'OmicsMatic P247 comparison'})
            with urllib.request.urlopen(req,timeout=180) as response:
                data = response.read(size+1)
            assert len(data)==size, url
            return data
        except OSError:
            if attempt==2:
                raise
            time.sleep(4)


def names(xlsx):
    ns = {'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with zipfile.ZipFile(xlsx) as book:
        sheets = ET.fromstring(book.read('xl/workbook.xml')).findall('.//s:sheet',ns)
        assert sheets[0].attrib['name']=='Supp.Table 1'
        strings = [''.join(e.itertext()) for e in ET.fromstring(book.read('xl/sharedStrings.xml')).findall('s:si',ns)] \
                if 'xl/sharedStrings.xml' in book.namelist() else []
        cells = {}
        for cell in ET.fromstring(book.read('xl/worksheets/sheet1.xml')).findall('.//s:c',ns):
            key = cell.attrib['r']
            if key[0] not in 'DF':
                continue
            t = cell.attrib.get('t')
            value = cell.findtext('s:v',None,ns) if t!='inlineStr' else ''.join(cell.itertext())
            if value is not None:
                cells[key] = strings[int(value)] if t=='s' else value
        assert cells['D2']=='Locus' and cells['F2']=='Target set'
        selected = [cells['D'+str(i)] for i in range(3,347) if cells.get('F'+str(i))=='CMRG']
        assert len(selected)==len(set(selected))==256
        return ('\n'.join(selected)+'\n').encode()


def inputs(root):
    records = {}
    for name,(url,size,sha) in PIN.items():
        data = verify_or_save(root/name,sha,lambda:download(url,size))
        records[name] = dict(url=url,bytes=len(data),sha256=sha)
    for name,(archive,member,sha) in MEMBERS.items():
        with tarfile.open(root/archive,'r:gz') as t:
            data = verify_or_save(root/name,sha,lambda:t.extractfile(member).read())
        records[name] = dict(archive=archive,member=member,bytes=len(data),sha256=sha)
    loci = verify_or_save(root/LOCI,'5e17b460233a95d29856b575f54ef8d3082458a282ed56c0a12fd93481b7c270',
                          lambda:names(root/TABLE))
    records[LOCI] = dict(source=TABLE,selection='Supp.Table 1, D where F=CMRG, original order, UTF-8 LF',
                        bytes=len(loci),sha256=digest(loci))
    raw = gzip.decompress((root/SOURCE).read_bytes())
    assert digest(raw)=='de780c9ef80ac0af6f1771565bda43c9f01e65e8bfd6ea96a577078c3dd1aec5'
    records[SOURCE]['uncompressed_sha256'] = digest(raw)
    return records,raw,set(loci.decode().splitlines())


def decimal_string(value):
    return format(Decimal(str(value)).normalize(), 'f')


def reference(raw, whitelist):
    # Independently reproduce plots/varcall.r lines 5–42 and 92–96 using explicit strata.
    data = csv.DictReader(io.StringIO(raw.decode('utf8')), delimiter='\t')
    keep = {('pangenie','0'):'Any', ('pangenie','10'):'High',
            ('locityper','0'):'Any', ('locityper','1'):'High', ('nygc','0'):'High'}
    groups = defaultdict(list)
    missing = discrepancies = supplied = retained = 0
    seen = set()
    for row in data:
        supplied += 1
        if row['tool']=='pangenie':
            seen.add(row['locus'])
        filter_name = keep.get((row['tool'],row['threshold']))
        if filter_name is None or row['locus'] not in whitelist:
            continue
        retained += 1
        key = row['tool'],row['type'],filter_name,row['threshold'],row['locus']
        absent = row['fn']=='NA'
        missing += int(absent)
        counts = [Decimal(row[col]) for col in ['tp_base','tp_call','fp']]
        counts.append(Decimal(0 if absent else row['fn']))
        if not absent and counts[0]+counts[3]!=Decimal(row['total_base']):
            discrepancies += 1
        groups[key].append(counts)
    assert supplied==324657 and seen==whitelist and discrepancies==28, (supplied,len(seen),discrepancies)
    output = io.StringIO()
    emit = csv.writer(output,delimiter='\t',lineterminator='\n').writerow
    emit('scope locus tool type filt threshold n tp_base tp_call fp fn precision recall f1'.split())
    high = defaultdict(list)
    getcontext().prec = 34
    for key,values in sorted(groups.items()):
        tool,typ,filter_name,threshold,locus = key
        tb,tc,fp,fn = totals = tuple(map(sum,zip(*values)))
        p = float(tc/(tc+fp)) if tc+fp else 1.
        r = float(tb/(tb+fn)) if tb+fn else 1.
        f = 2*p*r/(p+r) if p+r else 0.
        scores = p,r,f
        emit(['locus',locus,tool,typ,filter_name,threshold,len(values),
              *map(decimal_string,totals),*map(decimal_string,scores)])
        if filter_name=='High':
            high[key[:-1]].append(scores)
    summary = {}
    for key,values in sorted(high.items()):
        assert len(values)==256, (key,len(values))
        for label,fun in [('mean',statistics.mean),('median',statistics.median)]:
            metrics = [format(Decimal(str(fun(column))).quantize(Decimal('0.001')),'f') for column in zip(*values)]
            emit([label,'.',*key,len(values),'NA','NA','NA','NA',*metrics])
            summary['/'.join((key[0],key[1],label))] = dict(zip(['precision','recall','f1'],metrics))
    assert summary['pangenie/all/mean']==dict(precision='0.848',recall='0.843',f1='0.842')
    assert summary['pangenie/all/median']['f1']=='0.902'
    assert summary['pangenie/indels/mean']['f1']=='0.728'
    assert summary['locityper/all/mean']['f1']=='0.939'
    assert summary['nygc/all/mean']['f1']=='0.746'
    assert len(groups)==3840 and len(summary)==18
    return output.getvalue().encode(),dict(input_rows=supplied,selected_rows=retained,missing_FN_as_zero=missing,
        fractional_rounding_discrepancies=discrepancies,loci=len(whitelist),locus_rows=len(groups),
        summary_rows=len(summary),summary=summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ['java','jar','report']:
        parser.add_argument('--'+key,type=Path,required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Run Python with assertions enabled')
    script = Path(__file__).resolve()
    if not __debug__ or Path.cwd()==script.parent:
        parser.error('Run with assertions from a separate private scratch directory')
    if args.report.exists() or args.report.is_symlink():
        parser.error('Choose a new report file')
    root = Path.cwd()/'p247'
    assert not root.is_symlink() and root.resolve()==root
    root.mkdir(exist_ok=True)
    records,raw,loci = inputs(root)
    expected,results = reference(raw,loci)
    assert digest(expected)=='c1bd2ccecaaf26c0a8883d619ffb752e34fb97cf5838ad41bd345d2608be0306'
    with args.jar.open('rb') as f:
        jar = hashlib.file_digest(f,'sha256').hexdigest()
    run = Path(tempfile.mkdtemp(prefix='run-',dir=root))
    out = run/'result'
    subprocess.run([args.java,'-jar',args.jar.resolve(),'pangenie','compare',
                    '--source',root/SOURCE,'--loci',root/LOCI,'--out',out,'--no-config'],
                   cwd=run,capture_output=True,check=True,timeout=420)
    actual = (out/'comparison.tsv').read_bytes()
    if actual!=expected:
        a,b = expected.splitlines(),actual.splitlines()
        different = next((i for i,(x,y) in enumerate(zip(a,b),1) if x!=y),None)
        raise AssertionError(('aggregate mismatch',different,len(a),len(b),digest(actual)))
    with args.jar.open('rb') as f:
        assert jar==hashlib.file_digest(f,'sha256').hexdigest()
    for name,record in records.items():
        assert digest((root/name).read_bytes())==record['sha256']
    results.update(jar_sha256=jar,verifier_sha256=digest(script.read_bytes()),
                   study='P247 Supplementary Fig. 3 and Supplementary Information section 2.1',
                   computation='Independent Python implementation of author plots/varcall.r lines 5-42,92-96',
                   inputs=records,comparison_sha256=digest(actual),comparison_bytes=len(actual),
                   comparison_data_rows=len(actual.splitlines())-1,exact_match=True)
    with args.report.open('x',encoding='utf8') as f:
        json.dump(results,f,indent=2,sort_keys=True)
        f.write('\n')
    print('P247 verified',results['comparison_data_rows'],results['comparison_sha256'])


if __name__=='__main__':
    main()
