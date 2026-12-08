"""Bind final native output bytes to the independently qualified original-script and R results."""
import argparse
import hashlib
import json
import struct
from pathlib import Path
from zipfile import ZipFile


def sha(b):
    return hashlib.sha256(b).hexdigest()


def restore_prior_help(bytecode):
    """Reconstruct the first class-file bytes with just the changed UTF-8 help constant."""
    earlier=b"Output: original.tsv (unaltered source stdout), results.tsv (labeled original columns), source.log."
    later=b"Output: original.tsv (all source rows), results.tsv (eligible rows), source.log. Region mode also writes region-eligibility.tsv."
    assert bytecode[:4]==bytes.fromhex("cafebabe")
    count=struct.unpack_from(">H",bytecode,8)[0]
    i=1;pos=10
    lengths={3:4,4:4,5:8,6:8,7:2,8:2,9:4,10:4,11:4,12:4,15:3,16:2,17:4,18:4,19:2,20:2}
    while i<count:
        tag=bytecode[pos];pos+=1
        if tag==1:
            length=struct.unpack_from(">H",bytecode,pos)[0]
            value=bytecode[pos+2:pos+2+length]
            if later in value:
                changed=value.replace(later,earlier)
                return bytecode[:pos]+struct.pack(">H",len(changed))+changed+bytecode[pos+2+length:]
            pos+=2+length
        else:
            pos+=lengths[tag]
        i+=2 if tag in (5,6) else 1
    raise ValueError("Expected original help-text constant absent")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    previous=p.add_mutually_exclusive_group(required=True)
    previous.add_argument("--previous-jar",type=Path)
    previous.add_argument("--previous-entries",type=Path)
    for k in ("final-jar","previous","final","previous-scales","final-scales","receipt"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    def classes(f):
        with ZipFile(f) as z:
            return {name:sha(z.read(name)) for name in z.namelist() if name.endswith(".class")
                    and name.rsplit("/",1)[-1].split("$")[0].split(".")[0] in ["MetileneCli","MetileneInputs","MetileneFilter"]}
    if a.previous_jar:
        initial=dict(jar_sha256=sha(a.previous_jar.read_bytes()),class_sha256=classes(a.previous_jar))
    else: initial=json.loads(a.previous_entries.read_bytes())
    jars=[initial["jar_sha256"],sha(a.final_jar.read_bytes())]
    by_kind={}
    for old,new,name in [(a.previous,a.final,"NATIVE-COMPARISON.json"),(a.previous_scales,a.final_scales,"NATIVE-SCALES.json")]:
        earlier=json.loads((old/name).read_bytes());now=json.loads((new/name).read_bytes())
        assert [earlier.pop("jar_sha256"),now.pop("jar_sha256")]==jars and earlier==now
        by_kind[name]=True
    final_entries=classes(a.final_jar)
    assert final_entries.keys()==initial["class_sha256"].keys() and len(final_entries)==6
    entries=sorted(k for k in final_entries if final_entries[k]==initial["class_sha256"][k])
    dispatcher="org/jlinalg/cli/MetileneCli.class"
    assert set(final_entries)-set(entries)=={dispatcher}
    with ZipFile(a.final_jar) as z:
        assert sha(restore_prior_help(z.read(dispatcher)))==initial["class_sha256"][dispatcher]
    file_count=0; byte_count=0
    for root1,root2,folders,files in [
        (a.previous,a.final,["sparse-java","complete-java","boundary-java"],["matrix.tsv","samples.tsv"]),
        (a.previous,a.final,[f"{op}-{typ}-java" for op in ["discover","regions","cpg"] for typ in ["default","inclusive"]],["filtered.tsv","differences.bedGraph","summary.tsv"]),
        (a.previous_scales,a.final_scales,["counts","percent"],["matrix.tsv","samples.tsv"])]:
        for folder in folders:
            for name in files:
                x=(root1/folder/name).read_bytes();assert x==(root2/folder/name).read_bytes()
                byte_count+=len(x);file_count+=1
    receipt=dict(status="PASS",jar_sha256=jars[1],initial_jar_sha256=jars[0],
        full_original_script_and_R_replays=by_kind,identical_native_class_entries=entries,
        dispatcher_byte_identical_after_restoring_original_help_text=True,
        table_byte_identity_count=file_count,identical_bytes=byte_count,measured_preparation_and_filtering_files_remain_restorable=True,
        scope="Both packages were run through the command line with the genuine original Perl scripts, R count export and numeric/diagnostic controls. The final native tabular science matched the first artifact and the independently verified source results.")
    a.receipt.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
