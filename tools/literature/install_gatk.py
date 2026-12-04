"""Install the checksum-pinned official local GATK JAR privately, when permitted."""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile

ROOT=Path(__file__).resolve().parents[2]
RELEASES=json.loads((ROOT/'docs/literature/gatk-germline-studies/RUNTIMES.json').read_text(encoding='utf-8'))
VERSION='4.7.0.0'
ARCHIVE_SHA256=RELEASES[VERSION]['archive_sha256']
JAR_SHA256=RELEASES[VERSION]['jar_sha256']
MARKER='.jlinalg-gatk.json'


def digest(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def available(environment,version=VERSION):
    release=RELEASES[version]
    try:
        marker=json.loads((environment/MARKER).read_text(encoding='utf-8'))
        return marker['version']==version and marker['archive_sha256']==release['archive_sha256'] and marker['jar_sha256']==release['jar_sha256'] and digest(environment/'gatk.jar')==release['jar_sha256']
    except (OSError,ValueError,KeyError):return False


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--allow-download',action='store_true')
    parser.add_argument('--version',choices=sorted(RELEASES),default=VERSION)
    parser.add_argument('--environment',type=Path)
    parser.add_argument('--archive',type=Path)
    parser.add_argument('--report',type=Path,default=ROOT/'build/literature-review/gatk-dependency')
    parser.add_argument('--java',default=shutil.which('java') or 'java');args=parser.parse_args()
    version=args.version
    release=RELEASES[version]
    environment=(args.environment or ROOT/'build'/('omics-gatk' if version==VERSION else 'omics-gatk-'+version)).resolve()
    archive=(args.archive or ROOT/'build/omics-gatk-download'/('gatk-'+version+'.zip')).resolve()
    report=args.report.resolve();report.mkdir(parents=True,exist_ok=True)
    record={'version':version,'source':release['url'],'archive_sha256':release['archive_sha256'],'jar_sha256':release['jar_sha256'],
        'environment':str(environment),'download_authorized':args.allow_download,'recorded_utc':dt.datetime.now(dt.timezone.utc).isoformat()}
    if available(environment,version):record['status']='available-not-yet-analysis-validated'
    elif not args.allow_download:record['status']='skipped-install-not-permitted'
    elif environment.exists():record.update(status='skipped-existing-environment',error='Unmanaged/integrity-failed runtime preserved; choose a new environment')
    else:
        try:
            if not archive.exists():
                archive.parent.mkdir(parents=True,exist_ok=True)
                with tempfile.NamedTemporaryFile(prefix='gatk-',suffix='.part',dir=report,delete=False) as stream:
                    temporary=Path(stream.name);record['download_staging_file']=str(temporary)
                    with urllib.request.urlopen(release['url'],timeout=60) as response:
                        total=0
                        while block:=response.read(1024*1024):
                            total+=len(block)
                            if total>release['archive_bytes']:raise ValueError('Release exceeds pinned size')
                            stream.write(block)
                if temporary.stat().st_size!=release['archive_bytes'] or digest(temporary)!=release['archive_sha256']:raise ValueError('Downloaded archive failed publisher integrity checks')
                temporary.replace(archive)
            if archive.stat().st_size!=release['archive_bytes'] or digest(archive)!=release['archive_sha256']:raise ValueError('Cached release failed publisher integrity checks; retained')
            environment.parent.mkdir(parents=True,exist_ok=True);staging=Path(tempfile.mkdtemp(prefix='.jlinalg-gatk-',dir=environment.parent));record['installation_staging_directory']=str(staging)
            with zipfile.ZipFile(archive) as source:
                candidates=[x for x in source.infolist() if x.filename==release['member']]
                if len(candidates)!=1 or candidates[0].file_size!=release['jar_bytes']:raise ValueError('Release local JAR member mismatch')
                with source.open(candidates[0]) as stream,(staging/'gatk.jar').open('xb') as target:shutil.copyfileobj(stream,target)
            if digest(staging/'gatk.jar')!=release['jar_sha256']:raise ValueError('Extracted local JAR integrity mismatch')
            (staging/MARKER).write_text(json.dumps({'version':version,'archive_sha256':release['archive_sha256'],'jar_sha256':release['jar_sha256'],'source':release['url']},indent=2)+'\n')
            staging.replace(environment);record['status']='installed-not-yet-analysis-validated'
        except Exception as failure:record.update(status='skipped-dependency-unavailable',error=str(failure))
    if not record['status'].startswith('skipped'):
        try:
            p=subprocess.run([args.java,'-jar',str(environment/'gatk.jar'),'BaseRecalibrator','--version'],capture_output=True,text=True,timeout=60)
            record['version_probe']={'exit_code':p.returncode,'stdout':p.stdout,'stderr':p.stderr}
            if p.returncode!=0 or version not in p.stdout+p.stderr:raise ValueError('Java could not load pinned GATK version')
        except Exception as failure:record.update(status='skipped-runtime-unavailable',error=str(failure))
    skipped=record['status'].startswith('skipped')
    record['action']=(f'Skip dependent analyses. Where permitted run python tools/literature/install_gatk.py --version {version} --allow-download and supply --gatk and the compatible --java. See docs/gatk-germline-studies.md. Correct the named cause and use a new private directory for an unmanaged installation.' if skipped else f'Supply --gatk {environment / "gatk.jar"} with the Java runtime for GATK {version}. Run the analysis checks separately.')
    path=report/'dependency-status.json'
    if path.exists():
        old=json.loads(path.read_text());record['history']=old.get('history',[])+[{k:v for k,v in old.items() if k!='history'}]
    path.write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    (report/'WARNINGS.md').write_text(('# GATK UNAVAILABLE - ANALYSIS SKIPPED\n\n'+record.get('error',record['status'])+'\n\nRequired action: '+record['action']+'\n') if skipped else '# GATK runtime available\n\nActual analysis validation remains separate.\n',encoding='utf-8')
    print(json.dumps(record));return 3 if skipped else 0


if __name__=='__main__':raise SystemExit(main())
