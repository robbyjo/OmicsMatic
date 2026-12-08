"""Archive original reusable public AADR index/annotation files and verify the published Shimao figure."""
import argparse,importlib.util,json
from pathlib import Path
BASE="gs://fhs-data/joehanes/omicsmatic/references/"
DATA="https://dataverse.harvard.edu/api/access/datafile/"
J="https://raw.githubusercontent.com/poseidon-framework/aadr-archive/7406a4162bbde48dbae41dc8e68381a30ce0116e/AADR_v66_p1_1240K/AADR_v66_p1_1240K.janno"
OBJECTS=[("aadr/official.snp","haproh/aadr-v66p1/AADR_v66_p1_1240K.snp",DATA+"13994514","Harvard Dataverse, AADR v66.p1 published marker index.",None),
("aadr/official.ind","haproh/aadr-v66p1/AADR_v66_p1_1240K.ind",DATA+"13994513","Harvard Dataverse, AADR v66.p1 published sample index.",None),
("aadr/janno","haproh/aadr-v66p1/AADR_v66_p1_1240K.janno",J,"Poseidon public release annotation index, Git revision 7406a4162bbde48dbae41dc8e68381a30ce0116e.",None),
("shimao-main.pdf","ancibd/P071-public-inputs-v1/PMC12711557.1.pdf","https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/PMC12711557.1.pdf","Shimao Nature article, including its original Extended Data Figure 5.","1796445602939196")]
def verify(root,ghelper,existing=None):
    spec=importlib.util.spec_from_file_location("gcs",ghelper);g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
    records=[]
    for i,(local,path,src,credit,gen) in enumerate(OBJECTS):
        if existing:gen=existing["objects"][i]["generation"]
        records.append(g.pin(g.session(),root,BASE+path,local,src,credit,gen))
    return dict(status="PASS",objects=records)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--helper",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();r=verify(a.root,a.helper)
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
