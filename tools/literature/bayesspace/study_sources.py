"""Check the specific archived commands supporting three BayesSpace catalog entries."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from urllib.request import Request,urlopen

GITHUB = "https://raw.githubusercontent.com/"
ATLAS = GITHUB + "DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/cf7eb72b1391ce8ad53cc0da62203d14df56d629/Pseudotime_trajectories/"
DSAD = GITHUB + "swaruplabUCI/DSAD_Spatial_Miyoshi_Morabito_2024/5775f130506d80917461fb27226f44130e2ba783/spatial/clustering/"
ZENODO = "https://zenodo.org/api/records/13321265/files/"
PINS = {
    "notebook":(ATLAS+"6_traDEGs_validation_Visium.ipynb","d8802c27436374cc2b0656bfcf82460c365ca5ecafa2d53907eed217d2bfb4ca"),
    "helper":(ATLAS+"functions.r","b57b20271b0d3a9644c04388a3ae3f199f88c29a329a3ed77251770573f403e2"),
    "human":(DSAD+"clustering_human.Rmd","061bab546202861e99d717c1d6d075c7ac5368c6919c7f4288cf3b98a85eb247"),
    "mouse":(DSAD+"clustering_mouse.Rmd","9aa5922df3927749fe6b2a1c2688b3c6a99b266e2e0995f21c6da94659b72073"),
    "28":(ZENODO+"Script_28.r/content","17cc343a76c2bafc22bf8b5962649096d31b0f1ad81902d1da5db6e1b96f7d1a"),
    "29":(ZENODO+"Script_29.r/content","c54808daabe613d43610932061d027179e121eeaca458519e47c540d2e029eb0"),
}


def audit():
    sources, code = {}, {}
    for key,(url,expected) in PINS.items():
        with urlopen(Request(url,headers={"User-Agent":"OmicsMatic-source-audit"}),timeout=60) as stream:
            data=stream.read()
        assert hashlib.sha256(data).hexdigest()==expected,key
        sources[key]=dict(url=url,sha256=expected,bytes=len(data))
        code[key]=data.decode("utf-8-sig")
    cells=json.loads(code["notebook"])["cells"]
    text="\n".join("".join(c["source"]) for c in cells)
    for term in ('fetch_data(type = "spatialDLPFC_Visium")',"group_by(BayesSpace_harmony_09, Sample_ID)","mean(PC1_avg, na.rm = TRUE)"):
        assert term in text,term
    for k,w in (("human",4),("mouse",8)):
        for term in ("n.PCs = 50","row_offset <- 100","col_offset <- 150",f"for(j in 1:{w})",'use.dimred = "HARMONY"'):
            assert term in code[k],(k,term)
    for k in ("28","29"):
        assert len(re.findall(r"nrep\s*=\s*10000,\s*burn.in\s*=\s*1000",code[k]))==8
        assert code[k].count("nrounds=0") == 4 and code[k].count("jitter_scale=3.5") == 4
    assert "rep(markers, each = ncol(" in code["29"] and "as.vector(enhanced_features_" in code["29"]
    return dict(sources=sources,study_findings={
        "P021":"Loaded archived nine-domain labels and averaged sample-specific module PC1 means, giving each available sample equal weight in the cluster mean.",
        "P085":"Human and mouse slides use 100-row and 150-column offsets, four versus eight image columns, 50 PCs and sample Harmony. Human code tests q=5 through 10. Mouse scripts explicitly test q=15, 10 and 20, while the article describes 10 through 20.",
        "P096":"All four samples in scripts 28 and 29 use 10000 iterations and 1000 burn-in for both spot and subspot fits. The paper reports 100000 and 10000. Script 28 tests eight markers. Script 29 adds RERGL and labels column-major expression values with repeated marker blocks."
    })


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    args.out.write_bytes((json.dumps(audit(),indent=2)+"\n").encode())
