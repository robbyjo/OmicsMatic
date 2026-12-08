"""Summarize the truth-calibrated changing population check and retain its aggregate scientific products."""
import argparse,csv,gzip,hashlib,json,math,os,statistics,tarfile
from pathlib import Path
from original_comparison import sha,table
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);r=a.parse_args().root.resolve()
    report=json.loads((r/"ORIGINAL-COMPARISON.json").read_text());sha_jar=report["jar_sha256"]
    src=json.loads((r/"bottleneck-source.json").read_text())
    tar=r/"refs/demographies.tar.gz"
    with tarfile.open(tar) as t:truth={int(s.split()[0]):float(s.split()[1]) for s in t.extractfile("BigBottleneck.demo").read().decode().splitlines() if "\t" in s}
    histories=[]
    parts={f"HIST/{p.name}":p for p in sorted((r/"direct/bottleneck-hist/HIST").glob("*.hist"))};assert len(parts)==39
    for label in ["bottleneck-fixed","bottleneck-regularised","bottleneck-default100"]:
        dest=r/"direct"/label/"HapNe";measured=table(dest/"hapne.csv");series=[(int(row["TIME"]),int(row["Q0.5"]),int(row["Q0.025"]),int(row["Q0.975"])) for row in measured];assert len(series)==100
        known=[(v,truth[t]) for t,v,_,_ in series];log_error=[math.log(v/n) for v,n in known]
        ages={t:dict(median=v,truth=truth[t]) for t,v,_,_ in series if t in [1,12,24,25,36,50,75,100]}
        record=report["source_tests"][label]
        for f in ("hapne.csv","hapne.boot"):
            assert sha(dest/f)==record["identical_products"][f];parts[label+"/"+f]=dest/f
        histories.append(dict(profile=label,replicates=record["bootstrap_replicates"],generations=len(series),rms_log_relative_error=math.sqrt(statistics.mean(e**2 for e in log_error)),mean_absolute_log_relative_error=statistics.mean(map(abs,log_error)),truth_within_smoothed_95pct_bounds=sum(lo<=truth[t]<=hi for t,_,lo,hi in series),selected_generations=ages))
    truth_meta=dict(status="PASS",archive_doi="10.5281/zenodo.10024900",source_md5=src["source_md5"],replicate=src["chosen_replicate"],source_arms=39,published_true_segments=src["records"],haplotype_census=src["census"],replicate_1_incomplete_members=src["rejected_replicate_1_truncated_gzip_members"],histories=histories)
    (r/"ORIGINAL-TRUTH.json").write_text(json.dumps(truth_meta,indent=2)+"\n")
    private=Path.home()/".local/share/omicsmatic/hapne-ibd/source-qualification";private.mkdir(parents=True,exist_ok=True,mode=0o700)
    archive=private/("bottleneck-rep2-"+sha_jar[:16]+".tar.gz");index={n:sha(p) for n,p in parts.items()}
    if not archive.exists():
        tmp=archive.with_suffix(".partial")
        with tmp.open("xb") as f,gzip.GzipFile(fileobj=f,mode="wb",filename="",mtime=0) as gz,tarfile.open(fileobj=gz,mode="w|") as t:
            for n,p in sorted(parts.items()):
                m=tarfile.TarInfo(n);m.size=p.stat().st_size;m.mode=0o600
                with p.open("rb") as inp:t.addfile(m,inp)
        tmp.chmod(0o600);tmp.rename(archive)
    with tarfile.open(archive) as t:
        assert set(t.getnames())==set(index)
        for name,digest in index.items():assert hashlib.file_digest(t.extractfile(name),"sha256").hexdigest()==digest
    inv=archive.with_suffix(".members.json");inv.write_text(json.dumps(index,indent=2)+"\n");inv.chmod(0o600)
    custody=dict(status="PASS",private_location="$HOME/.local/share/omicsmatic/hapne-ibd/source-qualification/"+archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,all_members_verified=len(index),data="39 aggregate measured-from-simulation histograms and three original trajectories with raw bootstrap draws. Published inputs and demographic truth are versioned in ORIGINAL-REFERENCES.json. This archive contains the independent full-genome simulation qualification.",jar_sha256=sha_jar)
    (r/"ORIGINAL-RETENTION.json").write_text(json.dumps(custody,indent=2)+"\n")
if __name__=="__main__":main()
