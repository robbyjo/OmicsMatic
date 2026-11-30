"""Verify literal WhatsHap public dispatch while preserving the whole 200-family catalog."""
import argparse
import base64
import difflib
import gzip
import hashlib
import io
import json
from pathlib import Path

import bismark_yap_workflow_catalog as prior
from catalog_source_integrity import reverse_delta

ROOT=Path(__file__).resolve().parents[2]
CLI=prior.CLI
BEFORE='docs/literature/whatshap-dispatch-validation'
COMPAT=prior.DATA+'/whatshap-dispatch-shared-source-compatibility.json'
EDITS=[
    ('        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))',
     '        if (arguments.length > 0 && arguments[0].equals("whatshap-tools"))\n            return WhatsHapToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))'),
    ('              java -jar omicsmatic-<version>.jar yap168-tools --help\n',
     '              java -jar omicsmatic-<version>.jar yap168-tools --help\n              java -jar omicsmatic-<version>.jar whatshap-tools --help\n')]


def identity(raw):
    return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def delta(name,before,after):
    old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
    for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
        if op=='equal':continue
        raw=b''.join(old[i:j]);buffer=io.BytesIO()
        with gzip.GzipFile(fileobj=buffer,mode='wb',mtime=0,filename='')as output:output.write(raw)
        edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=hashlib.sha256(b''.join(new[a:b])).hexdigest(),before_bytes=len(raw),before_chunk_sha256=hashlib.sha256(raw).hexdigest(),before_gzip_base64=base64.b64encode(buffer.getvalue()).decode()))
    row=dict(path=name,before_bytes=len(before),before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=hashlib.sha256(after).hexdigest(),edits=edits)
    prior.require(reverse_delta(after,row)==before,'Literal public source inverse differs');return row


def compatibility(root):
    before=(root/BEFORE/'JLinAlgCli-before.java.txt').read_bytes();after=(root/CLI).read_bytes();expected=before
    for old,new in EDITS:
        old,new=old.encode(),new.encode();prior.require(expected.count(old)==1,'Nonunique literal public dispatch edit');expected=expected.replace(old,new,1)
    prior.require(after==expected,'Only the literal WhatsHap dispatch/help insertion is allowed')
    checkpoint=prior.read(root/BEFORE/'CHECKPOINT.json');prior.require(identity(before)==checkpoint['before']and identity(after)==checkpoint['after']and checkpoint['scientific_source_modified']is False,'Public interface checkpoint differs')
    baseline=prior.read(root/prior.FOLDER/'BASELINE.json');prior.require(identity(before)==baseline['sources'][CLI],'The exact 200-family dispatcher predecessor differs')
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['whatshap'],scope='Exact public command/help insertion only. No scientific source change, old qualification refresh, catalog-family credit or paper-review credit.',paths=[delta(CLI,before,after)])


class PriorRoot:
    def __init__(self,root):self.root=root
    def __truediv__(self,name):return self.root/(BEFORE+'/JLinAlgCli-before.java.txt'if str(name)==CLI else name)
    def resolve(self):return self.root.resolve()


def check(root):
    prior.require(prior.read(root/COMPAT)==compatibility(root),'Literal dispatch compatibility record differs')
    prior.require(prior.check(PriorRoot(root))==prior.totals(),'The complete 200-family catalog predecessor differs')
    return dict(status='PASS_LITERAL_DISPATCH_AND_COMPLETE_200_FAMILY_PREDECESSOR',totals=prior.totals(),catalog_credit=0)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--write',action='store_true');a=p.parse_args();root=a.root.resolve()
    if a.write:
        with(root/COMPAT).open('xb')as output:output.write((json.dumps(compatibility(root),indent=2)+'\n').encode())
    print(json.dumps(check(root),indent=2))
