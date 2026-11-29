"""Inspect an existing private original runtime; never install or refresh a report."""
from pathlib import Path
import hashlib, json, os, platform, subprocess, sys, traceback

def pin(p):
    h=hashlib.sha256(); n=0
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b); n+=len(b)
    return dict(bytes=n,sha256=h.hexdigest())

def put(p,v):
    raw=(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf-8')
    with Path(p).open('xb') as f: f.write(raw)

def inventory(home):
    result={}
    for root,dirs,files in os.walk(str(home),followlinks=False):
        dirs[:]=[n for n in dirs if n!='__pycache__']
        for name in sorted(dirs+files):
            p=Path(root)/name; rel=p.relative_to(home).as_posix()
            if name.endswith(('.pyc','.pyo')): continue
            if p.is_symlink():
                if home not in p.resolve(strict=True).parents: raise ValueError('Runtime link escapes root: '+rel)
                result[rel]=dict(kind='symlink',target=os.readlink(str(p)))
            elif p.is_dir(): result[rel]=dict(kind='directory',mode=p.stat().st_mode&511)
            elif p.is_file(): result[rel]=dict(kind='file',mode=p.stat().st_mode&511,**pin(p))
            else: raise ValueError('Nonregular runtime member: '+rel)
    return result

def probe(lock,edition):
    import importlib.metadata as im, celltypist
    if platform.python_version()!=lock['python_version']: raise ValueError('Unqualified Python version')
    expected=lock['editions'][edition]
    if celltypist.__version__!=edition: raise ValueError('Wrong original CellTypist edition')
    actual={d.metadata['Name'].lower().replace('_','-'):d.version for d in im.distributions()}
    for name,version in expected['distributions'].items():
        if actual.get(name.lower().replace('_','-'))!=version: raise ValueError('Unqualified dependency '+name)
    package=Path(celltypist.__file__).resolve().parent
    found={p.relative_to(package).as_posix():pin(p) for p in package.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ['.pyc','.pyo']}
    if found!=expected['original_files']: raise ValueError('Installed original source/data payload differs from immutable source archive')
    import numpy,scipy,pandas,sklearn,scanpy,anndata,igraph,leidenalg,matplotlib
    loaded=set()
    for line in Path('/proc/self/maps').read_text().splitlines():
        fields=line.split(None,5)
        if len(fields)==6 and fields[5].startswith('/'):
            p=Path(fields[5]);
            if p.is_file():loaded.add(str(p.resolve(strict=True)))
    return dict(edition=edition,python_version=platform.python_version(),package_root=str(package),distributions=actual,original_payload_unchanged=True,probe_loaded_files=sorted(loaded))

if __name__=='__main__':
    if len(sys.argv)==4 and sys.argv[1]=='--probe':
        print(json.dumps(probe(json.loads(Path(sys.argv[2]).read_bytes()),sys.argv[3]),allow_nan=False));sys.exit(0)
    if len(sys.argv)!=6:
        sys.exit('Usage: python3 bind_runtime.py LOCK.json EDITION PRIVATE_RUNTIME_HOME PYTHON NEW_BINDING_DIRECTORY')
    lockpath=Path(sys.argv[1]).resolve(strict=True);edition=sys.argv[2];home=Path(sys.argv[3]);python=Path(sys.argv[4]);out=Path(sys.argv[5])
    out.mkdir()
    try:
        if platform.system()!='Linux' or platform.machine()!='x86_64': raise RuntimeError('SKIP3: qualified Linux x86_64 required')
        if not home.is_absolute() or home.resolve(strict=True)!=home or home not in python.resolve(strict=True).parents: raise ValueError('Canonical contained private runtime required')
        lock=json.loads(lockpath.read_bytes());assert edition in lock['editions']
        env=dict(PATH=str(python.parent)+':/usr/bin:/bin',LC_ALL='C.UTF-8',LANG='C.UTF-8',TZ='UTC',MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1',CELLTYPIST_FOLDER=str(out/'celltypist-cache'),MPLCONFIGDIR=str(out/'matplotlib-cache'),NUMBA_CACHE_DIR=str(out/'numba-cache'))
        argv=[str(python),'-I','-B',str(Path(__file__).resolve()),'--probe',str(lockpath),edition]
        put(out/'COMMAND.json',dict(argv=argv,environment=env));p=subprocess.run(argv,env=env,cwd=out,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        (out/'probe.stdout').write_bytes(p.stdout);(out/'probe.stderr').write_bytes(p.stderr)
        if p.returncode: raise RuntimeError('SKIP3: exact imports, versions or original package payload unavailable; inspect probe.stderr')
        health=json.loads(p.stdout);put(out/'probe.json',health)
        payload=inventory(home);host={}
        # Wheel initializers preload private dependencies (notably igraph/Leiden).
        # ldd on an isolated wheel sublibrary does not reproduce that loader state.
        # Pin actual probe mappings and the interpreter's resolved host closure.
        for name in health['probe_loaded_files']:
            p=Path(name)
            if home not in p.parents:host[name]=dict(mode=p.stat().st_mode&511,**pin(p))
        natives=[python.resolve()]
        for native in natives:
            child=subprocess.run(['/usr/bin/ldd',str(native)],env=dict(PATH='/usr/bin:/bin',LC_ALL='C'),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            if b'not found' in child.stdout: raise RuntimeError('SKIP3: missing native library for '+str(native))
            for line in child.stdout.decode('utf-8','strict').splitlines():
                words=line.replace('=>',' ').split()
                for word in words:
                    if word.startswith('/'):
                        lib=Path(word).resolve(strict=True)
                        if home not in lib.parents: host[str(lib)]=dict(mode=lib.stat().st_mode&511,**pin(lib))
        for name in ['/usr/bin/setsid','/usr/bin/prlimit']:
            p=Path(name).resolve(strict=True);host[str(p)]=dict(mode=p.stat().st_mode&511,**pin(p))
        put(out/'runtime-binding.json',dict(kind='BOUND_ORIGINAL_CELLTYPIST_CPU',edition=edition,python=str(python),runtime_home=str(home),profile=pin(lockpath),binder=pin(Path(__file__)),probe=pin(out/'probe.json'),runtime_files=payload,host_files=host,installation_performed=False,old_reports_refreshed=False))
        put(out/'COMPLETED.json',dict(status='PASS_EXISTING_ORIGINAL_CELLTYPIST_RUNTIME_BINDING',edition=edition,analysis_performed=False))
        print('BOUND_ORIGINAL_CELLTYPIST_CPU',edition,len(payload),len(host))
    except BaseException as e:
        put(out/'FAILURE.json',dict(status='SKIP3_RUNTIME_NOT_BOUND',cause=repr(e),required_action='Read probe.stderr and diagnostics. Install the exact permitted dependencies in a dedicated runtime, preserve this failed attempt, and bind into a NEW directory. Dependent analysis must be skipped.'))
        (out/'failure-stack.txt').write_text(traceback.format_exc());raise
