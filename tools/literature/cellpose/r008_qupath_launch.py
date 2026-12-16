from pathlib import Path
import os,subprocess,sys

def launch(stage):
    root=stage/'qupath-runtime/QuPath'
    import shutil
    binary=root/'bin/QuPath'
    binary.chmod(binary.stat().st_mode|0o100)
    # The published Linux archive lacks executable bits on both launcher and JDK helper.
    helper=root/'lib/runtime/lib/jspawnhelper'
    helper.chmod(helper.stat().st_mode|0o100)
    config=root/'lib/app/QuPath.cfg'
    extension=stage/'qupath-extension-cellpose-0.8.0.jar'
    # Register the unmodified extension only in this disposable private distribution.
    line='app.classpath=$APPDIR/'+extension.name
    if line not in config.read_text().splitlines():
        shutil.copyfile(extension,root/'lib/app'/extension.name)
        config.write_text(config.read_text().replace('[Application]','[Application]\n'+line,1))
    py=Path(os.environ['R008_CELLPYTHON'])
    for name,d,x,cap in [('qp17-calibrated',17,4,1.5),('qp30-calibrated',30,4,1.5),('qp17-noexpand-calibrated',17,0,1.5),('qp17-loose-cap',17,4,5.0)]:
        dst=stage/name;dst.mkdir()
        env=dict(os.environ,JAVA_TOOL_OPTIONS='-Xmx1500m -XX:ActiveProcessorCount=2',R008_OUTPUT=str(dst),R008_CELLPYTHON=str(py),R008_DIAMETER=str(d),R008_UM_PER_PIXEL=str(1/2.649006),R008_EXPANSION=str(x),R008_CONSTRAIN=str(cap),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',CUDA_VISIBLE_DEVICES='')
        args=['xvfb-run','-a',str(binary),'script','-i',str(stage/'region006-DAPI2-center.tif'),str(stage/'r008_qupath.groovy')]
        with (dst/'console.log').open('w') as log:
            subprocess.run(args,cwd=dst,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        if not (dst/'complete.txt').is_file():
            raise RuntimeError('No verified QuPath object output: '+name)
        print(name,(dst/'complete.txt').read_text().strip())
if __name__=='__main__':launch(Path(sys.argv[1]).resolve())