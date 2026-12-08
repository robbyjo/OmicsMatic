"""Copy genuine per-contig count statistics immediately before IsoQuant unlinks them."""
import os
from pathlib import Path
import runpy
import shutil
import sys

if __name__ == "__main__":
    stage, install = map(lambda name: Path(name).resolve(), sys.argv[1:])
    inputs = stage/"inputs"
    recovery = stage/"usable-statistics"
    recovery.mkdir(exist_ok=True)
    home = recovery/"home"
    home.mkdir(exist_ok=True)
    os.environ["HOME"] = str(home)
    src = install/"source"
    def observe(event, args):
        if event == "os.remove" and isinstance(args[0],(str,bytes)):
            path = Path(os.fsdecode(args[0]))
            if path.name.endswith("_counts.tsv.stats") and path.is_file():
                destination = recovery / (path.parent.name + "__" + path.name)
                if destination.exists():
                    assert destination.read_bytes() == path.read_bytes()
                else:
                    shutil.copyfile(path,destination)
    sys.addaudithook(observe)
    sys.path.insert(0,str(src))
    sys.argv = [str(src/"isoquant.py"),"--reference",str(inputs/"chr22.fa"),"--genedb",str(inputs/"chr22.gtf"),
                "--bam",str(inputs/"mcf7.bam"),"--data_type","nanopore","--no_model_construction",
                "--normalization_method","usable_reads","--transcript_quantification","with_ambiguous","--threads","1",
                "--prefix","observed","--output",str(recovery/"run")]
    runpy.run_path(sys.argv[0],run_name="__main__")
