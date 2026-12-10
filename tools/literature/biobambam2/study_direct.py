"""Replay the archived P056 detection, clipping, support-tag sort and streaming duplicate commands."""
import argparse
from pathlib import Path
import subprocess

def run(argv, source, dest, log):
    with source.open('rb') as stream, dest.open('wb') as output, log.open('wb') as err:
        subprocess.run([str(v) for v in argv],stdin=stream,stdout=output,stderr=err,check=True)

def direct(panel, binaries, out):
    out.mkdir()
    tagged=out/'tagged.bam'
    run([binaries/'bamadapterfind','level=0'],panel/'raw.name.bam',tagged,out/'find.log')
    run([binaries/'bamadapterclip','verbose=0','level=0'],tagged,out/'clipped.bam',out/'clip.log')
    sort=[binaries/'bamsormadup','threads=24','SO=coordinate','level=0','verbose=0','fixmate=1','adddupmarksupport=1','tmpfile='+str(out/'sort.tmp')]
    run(sort,panel/'aligned.name.bam',out/'with-support.bam',out/'sort.log')
    mark=[binaries/'bamstreamingmarkduplicates','level=0','verbose=0','tmpfile='+str(out/'marks.tmp'),'M='+str(out/'metrics.txt')]
    run(mark,out/'with-support.bam',out/'marked.bam',out/'mark.log')

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('panel',type=Path);a.add_argument('bin_dir',type=Path);a.add_argument('out',type=Path);q=a.parse_args()
    direct(q.panel.resolve(),q.bin_dir.resolve(),q.out.resolve())
