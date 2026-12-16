"""Run independent reference checks on a packaged JAR. Use a new work directory."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O to enable all checks.")


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def command(label, *arguments, code=0):
    result = root / label
    p = subprocess.run([args.java, '-jar', args.jar, tool, *arguments, '--out', result,
                        '--no-config', '--no-log'],cwd=root,timeout=600,capture_output=True,text=True)
    assert p.returncode == code, (label,p.returncode,p.stderr)
    assert json.loads((result/'analysis-status.json').read_text())['exit_code'] == code
    if code:
        assert ('SKIP3' if code == 3 else 'FAIL2') in p.stderr
        assert not list(result.glob('*.tsv'))
    return result


def setup(*extra):
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('java','jar','work','receipt',*extra):
        parser.add_argument('--'+flag,type=lambda x: Path(x).resolve(),required=True)
    a = parser.parse_args()
    a.work.mkdir(parents=True)
    assert not a.receipt.exists()
    return a, a.work


def finish(**checks):
    report = dict(tool=tool,jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),exits=[0,2,3],**checks)
    with args.receipt.open("x",encoding="utf8") as f:
        print(json.dumps(report,indent=2),file=f)
    print(report)



def fixture(d):
    source = ('ACGT' * 200)
    target = list('C' * 900)
    target[80:380] = source[40:340]
    target[100] = 'G'
    target[500:800] = source[400:700][::-1].translate(str.maketrans('ATGC','TACG'))
    for name, chrom, seq in [('from','chr1',source),('to','chr2',''.join(target))]:
        (d/(name+'.fa')).write_bytes(('>'+chrom+'\n'+seq+'\n').encode())
        (d/(name+'.fa.fai')).write_bytes((f'{chrom}\t{len(seq)}\t6\t{len(seq)}\t{len(seq)+1}\n').encode())
    chain = ('chain 1200 chr1 800 + 40 340 chr2 900 + 80 380 1\n300\n\n'
             'chain 900 chr1 800 + 400 700 chr2 900 - 100 400 2\n300\n\n')
    (d/'map.chain').write_bytes(chain.encode())
    header = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=800>\n'
              '##FORMAT=<ID=ES,Number=A,Type=Float,Description="ALT effect estimate">\n'
              '##FORMAT=<ID=AF,Number=A,Type=Float,Description="ALT frequency">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRAIT\n')
    variants=[(61,'swap','A','G'),(110,'plus','C','A'),(131,'del','GT','G'),
              (391,'unmapped','G','A'),(443,'minus','G','A')]
    rows = [f'chr1\t{pos}\t{v}\t{ref}\t{alt}\t.\tPASS\t.\tES:AF\t0.25:0.1\n' for pos,v,ref,alt in variants]
    (d/'data.vcf').write_bytes((header+''.join(rows)).encode())
    lines = []
    for i,(start,end) in enumerate([(150,240),(401,594),(741,788)],1):
        for kind,l,r in [('gene',start,end),('transcript',start,end),('exon',start,end)]:
            tag=f'gene_id "g{i}"; gene_name "G{i}"; gene_type "protein_coding";'
            if kind!='gene':
                tag+=f' transcript_id "tx{i}"; transcript_name "Tx{i}"; transcript_type "protein_coding";'
            lines.append(f'chr1\ttest\t{kind}\t{l}\t{r}\t.\t+\t.\t{tag}\n')
    (d/'data.gtf').write_bytes(''.join(lines).encode())



def gff3(d):
    lines = ['##gff-version 3']
    for i,(start,end) in enumerate([(150,240),(401,594),(741,788)],1):
        for kind,tag in [('gene',f'ID=gene:g{i};Name=G{i};gene_id=g{i};biotype=protein_coding'),
                         ('mRNA',f'ID=transcript:tx{i};Parent=gene:g{i};transcript_id=tx{i};biotype=protein_coding'),
                         ('exon',f'Parent=transcript:tx{i};exon_id=e{i}')]:
            lines.append(f'chr1\ttest\t{kind}\t{start}\t{end}\t.\t+\t.\t{tag}')
    (d/'data.gff3').write_bytes(('\n'.join(lines)+'\n').encode())



def lines(path):
    return sorted(x for x in path.read_text().splitlines() if x and not x.startswith("#"))


def compare(label, fmt, exe, opts, direct):
    ok, bad = 'ok.' + fmt, 'bad.' + fmt
    folder = root / ('direct-' + label)
    folder.mkdir()
    cmd = [exe, *[str(folder / a) if a in (ok, bad) else a for a in direct]]
    subprocess.run(cmd, cwd=root, check=True, timeout=180, capture_output=True)
    tool_name = 'bcftools' if label == 'bcftools' else 'transanno'
    op = label if fmt == 'vcf' else 'transanno-genes'
    result = command(label, op, '--' + tool_name, exe, '--chain', chain,
                     '--input', root / ('data.' + fmt), *opts)
    for name, expected in [('mapped.', ok), ('rejected.', bad)]:
        assert lines(result / (name + fmt)) == lines(folder / expected), (label, name)
    row, = read(result / 'summary.tsv')
    assert [int(row[k]) for k in ['input','mapped','rejected']] == (
        [5,4,1] if fmt == 'vcf' else [3,2,1])
    mapped = [x.split('\t') for x in lines(folder / ok)]
    if fmt == 'vcf':
        assert {r[2]: (r[0], int(r[1]), r[3], r[4]) for r in mapped} == {
            'swap': ('chr2',101,'G','A'), 'plus': ('chr2',150,'C','A'),
            'del': ('chr2',171,'GT','G'), 'minus': ('chr2',758,'C','T')}
        swap, = [r[-1] for r in mapped if r[2] == 'swap']
        assert swap == ('-0.25:0.9' if label == 'bcftools' else '.:.')
        row['swap_ES_AF'] = swap
        assert 'unmapped' in lines(folder / bad)[0]
    else:
        assert {(r[0],r[6]) for r in mapped if r[2] == 'gene'} == {('chr2','+'), ('chr2','-')}
    records[label] = row


args, root = setup('bcftools','transanno')
tool = 'gwas-liftover'
fixture(root)
gff3(root)
chain = root / 'map.chain'
opts = ['--source',root/'from.fa','--target',root/'to.fa']
records = {}
compare('bcftools', 'vcf', args.bcftools, opts, [
    '+liftover','-Ov','-o','ok.vcf','data.vcf','--','-c','map.chain',
    '-s','from.fa','-f','to.fa','--reject','bad.vcf','--write-reject','--write-src'])
compare('transanno-vcf','vcf',args.transanno,opts,[
    'liftvcf','-r','from.fa','-q','to.fa','-c','map.chain','-v','data.vcf',
    '-o','ok.vcf','-f','bad.vcf'])
for fmt in ('gtf','gff3'):
    compare(fmt,fmt,args.transanno,['--format',fmt],[
        'liftgene','-c','map.chain','-o','ok.'+fmt,'-f','bad.'+fmt,'--format',fmt,'data.'+fmt])
command('missing','bcftools','--bcftools',root/'unavailable','--input',root/'data.vcf',
        '--chain',chain,*opts,code=3)
command('invalid','transanno-genes','--transanno',args.transanno,'--format','bad',
        '--input',root/'data.gtf','--chain',chain,code=2)
finish(records=records,bcftools=sha(args.bcftools),transanno=sha(args.transanno))
