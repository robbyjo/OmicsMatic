"""Verify all private installed OpenCRAVAT module members against the original source inventory."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('runtime',type=Path);p.add_argument('source_inventory',type=Path)
    p.add_argument('output',type=Path);args=p.parse_args()
    root=args.runtime.resolve();manifest=json.loads(args.source_inventory.read_text())
    report={'status':'PASS','source_inventory_sha256':sha(args.source_inventory),'modules':{},'verified_member_bytes':0,'verified_members':0}
    for mod in manifest['modules']:
        members={}
        for archive in mod['archives']:
            for item in archive['members']:
                name=item['name']
                dest=root/'modules'/mod['type']/mod['module']/name
                if dest.is_symlink() or not dest.is_file() or dest.stat().st_size!=item['bytes'] or sha(dest)!=item['sha256']:
                    raise ValueError('Reinstall this source member: '+mod['module']+'/'+name)
                members[name]=item['bytes']
        report['modules'][mod['module']]=dict(version=mod['version'],data_version=mod['data_version'],installed_members=len(members))
        report['verified_members']+=len(members);report['verified_member_bytes']+=sum(members.values())
    version=subprocess.check_output([str(root/'bin/python'),'-c',"from importlib.metadata import version;print(version('open-cravat'))"],text=True).strip()
    assert version=='3.2.4';report['installed_framework']=version
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(report['verified_members'],report['verified_member_bytes'])

if __name__=='__main__':main()
