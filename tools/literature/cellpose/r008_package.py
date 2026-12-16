"""Run packaged original segmentation and native mask agreement on two fixed diameters."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

def run(stage,jar,python,weights):
    prefix=['java','-jar',str(jar),'cellpose']
    def command(args):
        subprocess.run(prefix+args+['--no-config','--no-log'],check=True)
    for d in (17,30):
        new=stage/('package-'+str(d))
        command(['segment-original','--image',str(stage/'region006-DAPI2-center.tif'),'--expected-major','2',
                 '--expected-version','2.0','--model','nuclei','--python',str(python),'--weights',str(weights),
                 '--channels','0,0','--diameter',str(d),'--net-avg','true','--out',str(new)])
        command(['compare','--reference',str(stage/('direct-'+str(d))/'masks.tif'),
                 '--prediction',str(new/'masks.tif'),'--out',str(stage/('compare-'+str(d)))])
    command(['compare','--reference',str(stage/'package-17/masks.tif'),'--prediction',str(stage/'package-30/masks.tif'),
             '--out',str(stage/'compare-17-30')])
    (stage/'package-done.json').write_text(json.dumps({'jar_sha256':hashlib.sha256(jar.read_bytes()).hexdigest(),'direct_pairs':2,'sensitivity_pairs':1})+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('stage','jar','python','weights'):parser.add_argument(name,type=Path)
    a=parser.parse_args();run(a.stage,a.jar,a.python,a.weights)
