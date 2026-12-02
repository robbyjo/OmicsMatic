# SPDX-License-Identifier: GPL-3.0-or-later
"""Run actual identical-producing-JAR verification and record the observed result."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def pin(path):
    with path.open('rb') as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['bundle','jar','java','out']:parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--profile',required=True)
    args=parser.parse_args()
    if args.out.exists():raise SystemExit('NEW portable report required')
    jar=args.jar.resolve(strict=True);bundle=args.bundle.resolve(strict=True)
    producing=pin(jar);completion=pin(bundle/'COMPLETED.json')
    command=[str(args.java.resolve(strict=True)),'-Xmx4g','-cp',str(jar),'org.jlinalg.cli.AzimuthToolsCli','--verify',str(bundle)]
    options=dict(capture_output=True,text=True,encoding='utf8',errors='strict',timeout=900)
    if os.name=='nt':options['creationflags']=subprocess.BELOW_NORMAL_PRIORITY_CLASS
    process=subprocess.run(command,**options)
    if process.returncode or not process.stdout.startswith('PASS_PORTABLE_NATIVE_AZIMUTH_EXPORTED_TABLES'):
        raise SystemExit('FAIL2: portable source verification failed: '+process.stderr)
    if pin(jar)!=producing or pin(bundle/'COMPLETED.json')!=completion:raise SystemExit('FAIL2: producing source changed')
    result=dict(status='PASS_ACTUAL_PRODUCING_JAR_PORTABLE_NATIVE_VERIFICATION',profile=args.profile,
        exit=process.returncode,argv=command,producing_jar=producing,source_completion=completion,
        source_reexecuted=False,stdout=process.stdout,stderr=process.stderr,
        verifier_source=pin(Path(__file__).resolve()),whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],profile=args.profile,exit=process.returncode)))
