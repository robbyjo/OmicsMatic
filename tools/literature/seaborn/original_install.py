"""Install exact seaborn releases in separate user-prefix environments sharing pinned plotting dependencies."""
import hashlib,json,os,subprocess,sys
from pathlib import Path
RELEASES=("0.11.1","0.11.2","0.12.2")
DEPENDENCIES=("numpy==1.23.5","pandas==1.5.3","scipy==1.10.1","matplotlib==3.6.3","pillow==10.4.0","contourpy==1.1.1","cycler==0.12.1","fonttools==4.57.0","kiwisolver==1.4.7","packaging==24.2","pyparsing==3.1.4","python-dateutil==2.9.0.post0","pytz==2024.2","six==1.16.0","importlib-resources==6.4.5","zipp==3.20.2","typing-extensions==4.12.2")
def call(cmd):subprocess.run(list(map(str,cmd)),check=True)
def main(work,python,root):
    wheels=work/"wheels";wheels.mkdir(exist_ok=True,parents=True);root.mkdir(exist_ok=True,parents=True)
    common=root/"common"
    def venv(path):
        if not (path/"bin/python").exists():call([python,"-m","venv","--without-pip",path])
        return path/"bin/python"
    base=venv(common)
    pip=[sys.executable,"-m","pip","--python",base,"--disable-pip-version-check"]
    env={**os.environ,"PYTHONNOUSERSITE":"1","MPLCONFIGDIR":str(work/"matplotlib-cache"),"MPLBACKEND":"Agg"}
    call([*pip,"download","--only-binary=:all:","--no-deps","-d",wheels,*DEPENDENCIES])
    call([*pip,"install","--no-index","--find-links",wheels,"--no-deps",*DEPENDENCIES])
    base_site=subprocess.check_output([str(base),"-c","import sysconfig;print(sysconfig.get_path('purelib'))"],text=True).strip()
    results={}
    for v in RELEASES:
        py=venv(root/v);lib=Path(subprocess.check_output([str(py),"-c","import sysconfig;print(sysconfig.get_path('purelib'))"],text=True).strip())
        (lib/"omicsmatic-dependencies.pth").write_text(base_site+"\n")
        this=[sys.executable,"-m","pip","--python",py,"--disable-pip-version-check"]
        call([*this,"download","--only-binary=:all:","--no-deps","-d",wheels,"seaborn=="+v])
        call([*this,"install","--no-index","--find-links",wheels,"--no-deps","seaborn=="+v])
        code="import matplotlib,numpy,scipy,pandas,seaborn,sys,json;print(json.dumps({p.__name__:p.__version__ for p in (matplotlib,numpy,scipy,pandas,seaborn)}))"
        versions=json.loads(subprocess.check_output([str(py),"-c",code],env=env,text=True))
        assert versions["seaborn"]==v
        results[v]=versions
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    inventory={p.name:{"sha256":sha(p),"bytes":p.stat().st_size} for p in sorted(wheels.glob("*.whl"))}
    report={"status":"PASS","backend":"Agg","runtime":"$HOME/.local/opt/omicsmatic/seaborn/<release>/bin/python","python":subprocess.check_output([str(base),"-V"],text=True).strip(),"release_dependency_versions":results,"wheels":inventory}
    (work/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(*(Path(p).resolve() for p in sys.argv[1:]))
