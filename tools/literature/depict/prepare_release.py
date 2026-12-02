"""Extract the published DEPICT v1 rel194 enrichment runtime and its matched public references."""
import argparse
from contextlib import nullcontext
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import tarfile

SIZE=8849063455
SHA='bd8794d1af98e4b4fa9b627167510fe7b098c14c71d1463e4f7d85aa36436040'
BACKGROUND='nloci49_nperm500_kb500_rsq0.1_mhc25000000-35000000_colld0.5-collection-1000genomespilot-depict-150429'
ABSENT_BACKGROUND_IDS={57,69,71,171,182}


def selected(name):
    if name.startswith(('src/java/dist/','src/java/src/','example/')) or name in ('src/python/depict.py','src/python/depict_library.py','src/python/template.cfg','LICENSE','README.md'):
        return 'provider'
    if name.startswith(('data/mapping_and_annotation_files/','data/reconstituted_genesets/')):
        return 'reference'
    if name.startswith('data/backgrounds/'+BACKGROUND+'/') and re.fullmatch(r'permutation[1-9][0-9]*\.txt\.gz',PurePosixPath(name).name):
        return 'reference'
    if name.startswith('data/tissue_expression/GPL570EnsemblGeneExpressionPerTissue_DEPICT20130820_z_withmeshheader'):
        return 'reference'
    return None


def hashfile(path):
    h=hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()


def prepare(archive,output,resume=False):
    if archive.stat().st_size!=SIZE or hashfile(archive)!=SHA:
        raise ValueError('Expected the exact 8,849,063,455-byte public DEPICT v1 rel194 archive. Re-download and verify the source.')
    output.mkdir(mode=0o700,exist_ok=resume)
    if output.is_symlink() or any(p.is_symlink() for p in output.rglob('*')):
        raise ValueError('Use a private preparation directory without symlinks.')
    if (output/'release-manifest.json').exists():
        raise ValueError('This release is already prepared. Use a new directory.')
    files={}
    with subprocess.Popen(['gzip','-dc','--',str(archive)],stdout=subprocess.PIPE) as uncompressed:
        with tarfile.open(fileobj=uncompressed.stdout,mode='r|',bufsize=1<<20) as tar:
            for member in tar:
                tar.members.clear()  # Stream the large catalog of unneeded permutation intermediates.
                parts=PurePosixPath(member.name).parts
                if parts[:1]!=('DEPICT',) or '..' in parts or '\\' in member.name:
                    raise ValueError('Unsafe or unrecognized release path: '+member.name)
                name='/'.join(parts[1:])
                kind=selected(name)
                if not kind or member.isdir() or PurePosixPath(name).name.startswith('.'):
                    continue
                if not member.isfile() or name in files:
                    raise ValueError('Unsupported or duplicate release member: '+name)
                dest=output/name
                dest.parent.mkdir(parents=True,exist_ok=True)
                h=hashlib.sha256()
                existing=dest.exists()
                if existing and (not resume or not dest.is_file() or dest.stat().st_size!=member.size):
                    raise ValueError('Conflicting existing member: '+name)
                with tar.extractfile(member) as src,(nullcontext() if existing else dest.open('xb')) as dst:
                    for block in iter(lambda:src.read(1<<20),b''):
                        if dst is not None:
                            dst.write(block)
                        h.update(block)
                if dest.stat().st_size!=member.size or (existing and hashfile(dest)!=h.hexdigest()):
                    raise ValueError('Incomplete member: '+name)
                files[name]=dict(kind=kind,bytes=member.size,sha256=h.hexdigest())
        # Read any tar padding so gzip also verifies its trailer.
        while uncompressed.stdout.read(1<<20):
            pass
        if uncompressed.wait()!=0:
            raise ValueError('Compressed release integrity check failed.')
    names=set(files)
    expected={'data/backgrounds/'+BACKGROUND+'/permutation'+str(i)+'.txt.gz' for i in range(1,501) if i not in ABSENT_BACKGROUND_IDS}
    if {n for n in names if n.startswith('data/backgrounds/')}!=expected or any(n not in names for n in [
            'src/java/dist/Depict.jar','example/ldl_teslovich_nature2010_loci.txt',
            'data/reconstituted_genesets/reconstituted_genesets_150901.binary.dat',
            'data/tissue_expression/GPL570EnsemblGeneExpressionPerTissue_DEPICT20130820_z_withmeshheader.txt']):
        raise ValueError('Release lacks a required matrix, JAR, prepared example or background. Inspect the archive inventory.')
    actual={p.relative_to(output).as_posix() for p in output.rglob('*') if p.is_file()}
    if actual!=names:
        raise ValueError('Unexpected files in preparation directory.')
    manifest=dict(release='DEPICT v1 rel194',source_bytes=SIZE,source_sha256=SHA,files=files,
                  absent_original_background_ids=sorted(ABSENT_BACKGROUND_IDS))
    with (output/'release-manifest.json').open('x',encoding='utf8') as stream:
        json.dump(manifest,stream,indent=2,sort_keys=True)
        stream.write('\n')
    print('Prepared',len(files),'members and',len(expected),'matched background files.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('new_directory',type=Path)
    parser.add_argument('--resume',action='store_true',help='Verify every existing byte and complete an interrupted preparation.')
    args=parser.parse_args()
    prepare(args.archive,args.new_directory,args.resume)
