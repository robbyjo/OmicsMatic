"""Compare scientific row values from P123, Release 1.06 and the two packaged entry points."""
import argparse, hashlib, json, math, subprocess
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from study_published import read_tsv

def main(root,jar):
    root=root.resolve();jar=jar.resolve();p=json.loads((root/"STUDY-PUBLISHED.json").read_bytes())
    assert hashlib.sha256(jar.read_bytes()).hexdigest()=="8c944c3de4852f8889b208b5c0214064594aa00b795eea68b0c68de7272958be"
    out=root/"runs";checks={};sensitivity={};native_by_profile={}
    for name,design in p["profiles"].items():
        path=root/"prepared"/name;run=out/name
        corr=np.loadtxt(path/"cor.txt");expected={};round_diff=dict(beta=0,variance=0)
        for line in (path/"input.txt").read_text().splitlines():
            id_,*inputs=line.split();arr=np.array(list(map(float,inputs))).reshape((-1,2));b,se=arr.T
            cov=np.outer(se,se)*corr;ones=np.ones(len(b));w=np.linalg.solve(cov,ones);variance=1/sum(w)
            beta=np.dot(w,b)*variance;q=(b-beta)@np.linalg.solve(cov,b-beta)
            expected[id_]=[beta,variance,math.sqrt(variance),chi2.sf(beta**2/variance,1),q,chi2.sf(q,len(b)-1)]
        native={r["variant"]:r for r in read_tsv(run/"native/results.tsv")}
        wrapped={r["rsID"]:r for r in read_tsv(run/"original/results.tsv")}
        raw=(run/"upstream.txt").read_text().splitlines();cols=raw[0].split()
        direct={r[0]:dict(zip(cols,r)) for r in [s.split()for s in raw[1:]]}
        assert set(direct)==set(wrapped)==set(expected)==set(native)
        max_native=0;max_lsp_error=0.;round_variance_zero=0;compared=0
        for id_,vals in expected.items():
            n=native[id_];u=direct[id_];wr=wrapped[id_]
            for col,s in u.items():
                assert wr[col]==s,(name,id_,col,s,wr[col])
                compared+=1
            for col,val in zip(["beta","variance","se","p","q","q_p"],vals):
                value=float(n[col]);assert math.isclose(value,val,rel_tol=1e-10,abs_tol=1e-13),(name,id_,col,value,val)
                max_native=max(max_native,abs(value-val))
            assert math.isclose(float(u["LSp"]),float(n["p"]),rel_tol=1e-10,abs_tol=1e-300)
            max_lsp_error=max(max_lsp_error,abs(float(u["LSp"])-float(n["p"])))
            for col,expected_col,diff in [("LSs","beta","beta"),("LSse","variance","variance")]:
                err=abs(float(u[col])-float(n[expected_col]));assert err<=0.0050000001
                round_diff[diff]=max(round_diff[diff],err)
            round_variance_zero+=float(u["LSse"])==0
        released_file=path/"released.tsv";published={}
        if released_file.exists():
            baseline=read_tsv(released_file)
            for col in baseline[0]:
                if col=="variant":continue
                d=[abs(float(native[r["variant"]][col])-float(r[col])) for r in baseline]
                published[col+"_max_abs_difference"]=max(d)
            if "p" in baseline[0]:
                published["genome_wide_calls_matching"]=sum((float(native[r["variant"]]["p"])<5e-8)==(float(r["p"])<5e-8) for r in baseline)
            if "q_p" in baseline[0]:
                published["nominal_Q_calls_matching"]=sum((float(native[r["variant"]]["q_p"])<.05)==(float(r["q_p"])<.05) for r in baseline)
        checks[name]=dict(rows=len(native),literal_original_adapter_field_matches=compared,upstream_reported_Q="Q" in cols,original_rounded_variance_zero_rows=round_variance_zero,upstream_rounding_max_difference=round_diff,max_native_absolute_error_vs_numpy_scipy=max_native,max_upstream_vs_native_LSp_absolute_difference=max_lsp_error,released=published)
        native_by_profile[name]=native
    for method in ["p","ci"]:
        a=native_by_profile["overlap_"+method+"_inferred"];b=native_by_profile["overlap_"+method+"_zero"]
        sensitivity[method]=dict(rows=len(a),positive_overlap_increases_SE=sum(float(r["se"])>float(b[k]["se"])for k,r in a.items()),max_beta_shift=max(abs(float(r["beta"])-float(b[k]["beta"]))for k,r in a.items()),nominal_with_overlap=sum(float(r["p"])<.05 for r in a.values()),nominal_assuming_independence=sum(float(r["p"])<.05 for r in b.values()))
    a=native_by_profile["overlap_ci_inferred"];b=native_by_profile["overlap_p_inferred"]
    sensitivity["CI_vs_P_SE"]={"max_combined_SE_difference":max(abs(float(r["se"])-float(b[k]["se"]))for k,r in a.items()),"max_combined_beta_difference":max(abs(float(r["beta"])-float(b[k]["beta"]))for k,r in a.items())}
    m=out/"overlap_input";m.mkdir(exist_ok=True);(m/"studies.tsv").write_text("study cases controls\nAndlauer 4888 10395\nIMSGC 14802 26703\n")
    shared=p["workbook_tables"]["6"]["conditional_shared"];(m/"overlap.tsv").write_text(f"study1 study2 shared_cases shared_controls\nAndlauer IMSGC {shared[0]} {shared[1]}\n")
    if not (m/"native").is_dir():
        subprocess.run(["java","-jar",str(jar),"re2c","overlap-correlation","--studies",str(m/"studies.tsv"),"--overlap",str(m/"overlap.tsv"),"--out",str(m/"native")],cwd=m,check=True)
    inferred=np.loadtxt(m/"native/correlation.tsv");assert abs(inferred[0,1]-p["workbook_tables"]["6"]["conditional_rho"])<1e-14
    report=dict(status="PASS",jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),upstream_commit="67d2999bbb775e6a69748788ac01b7dfa60243be",conditional_matrix_native=float(inferred[0,1]),analyses=checks,sensitivity=sensitivity,total_profile_rows=sum(r["rows"]for r in checks.values()),total_original_adapter_fields=sum(r["literal_original_adapter_field_matches"] for r in checks.values()))
    (root/"STUDY-PACKAGE.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("jar",type=Path);args=a.parse_args();main(args.root,args.jar)
