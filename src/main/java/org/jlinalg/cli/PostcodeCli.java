/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R021. Direct PoSTcode fit on measured intensities and native thresholding of the posterior. */
final class PostcodeCli {
    private PostcodeCli() {}
    private static final String HASH="58afae7b8954cd62aa7ac126e31b95b438ca3fcc5e65eb4e1a979362dc9dce48";
    private static final Set<String> SPECIAL=Set.of("background","infeasible","nan");
    private static final List<String> KEYS=List.of("spot","x","y");
    private static final String HELP="""
            postcode decode --spots intensities.tsv --codebook colors.tsv --python EXE
              --decoder decoding_functions.py --out NEW [--threshold 0.6] [--seed 1] [--timeout 3600]
            postcode call --posterior posterior.tsv --out NEW [--threshold 0.6]
            Measured rows have spot,x,y,r1c1,r1c2,...,r2c1,... in round-major order.
            Codebook rows have name,r1,r2,... with one-based channel numbers. All tables use tabs.
            Decode runs the pinned original Pyro model on CPU. Call reuses a posterior in Java.
            Only named targets with probability strictly above the threshold are accepted.
            Review rejected spots and source version differences in docs/literature/postcode.md.
            SKIP3 restore missing file or runtime. FAIL2 fix input, version or model diagnostics.""";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.println(HELP); return 0; }
        try {
            var keys=switch(args[0]) {
                case "decode" -> Set.of("spots","codebook","python","decoder","out","threshold","seed","timeout");
                case "call" -> Set.of("posterior","out","threshold");
                default -> throw new IOException("Select decode or call");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("postcode",args[0],opts,out,err,(dir,m,w)->{
                double threshold=number(opts.getOrDefault("threshold","0.6"),"threshold");
                if (threshold<0 || threshold>1) throw new IOException("Use a threshold from 0 through 1");
                m.put("threshold",threshold);
                m.put("decision","first maximum, named target and strict greater-than");
                if (args[0].equals("decode")) {
                    decode(opts,dir,m,w);
                    call(dir.resolve("posterior.tsv"),dir,threshold,m,w);
                } else {
                    var posterior=input(opts,"posterior");
                    m.put("posterior_sha256",posterior.sha256());
                    call(posterior.path(),dir,threshold,m,w);
                    posterior.check();
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See postcode --help.");
            return 2;
        }
    }

    private static void decode(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w)
            throws Exception {
        Pin spots=input(opts,"spots"),codes=input(opts,"codebook"),source=input(opts,"decoder");
        if (!HASH.equals(source.sha256()))
            throw new IOException("Decoder checksum mismatch. Restore the exact file specified in postcode.md");
        Path py=Path.of(FollowupSupport.required(opts,"python")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(py) || !Files.isExecutable(py))
            throw new VariantScoreAnalysis.Unavailable("Install the Python environment from postcode/requirements.txt");
        int seed=FollowupSupport.integer(opts,"seed",1,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path runner=dir.resolve("decode.py"),log=dir.resolve("model.log");
        Files.writeString(runner,ENGINE);
        int code=process(List.of(py.toString(),"-I","-B","-X","utf8",runner.toString(),
                source.path().toString(),HASH,spots.path().toString(),codes.path().toString(),
                Integer.toString(seed)),log,dir,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Check postcode/requirements.txt. "+diagnostic(log));
        if (code!=0) throw new IOException("Decoder failed with exit "+code+". "+diagnostic(log));
        spots.check();
        codes.check();
        source.check();
        for (String name:List.of("posterior.tsv","fit.tsv","normalization.tsv","runtime.tsv")) {
            Path p=dir.resolve(name);
            if (!Files.isRegularFile(p) || Files.size(p)==0)
                throw new IOException("Missing model output "+name);
            m.put(name+"_sha256",FollowupSupport.hash(p));
        }
        m.put("seed",seed);
        m.put("iterations",60);
        m.put("spots_sha256",spots.sha256());
        m.put("codebook_sha256",codes.sha256());
        m.put("decoder_sha256",source.sha256());
        m.put("python_executable_sha256",FollowupSupport.hash(py));
        Files.delete(runner);
        w.add("Study reports v1.0. The upstream source package declares 0.1. Review the pinned revision and model.log.");
        w.add("Confirm spot extraction settings separately. Inspect fit.tsv before accepting the result.");
    }

    static void call(Path file,Path dir,double threshold,Map<String,Object> m,List<String> warnings)
            throws IOException {
        var seen=new HashSet<String>();
        int accepted=0,special=0,nan=0;
        try (var table=open(file,"spot","x","y","background","infeasible");
             var writer=CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("calls.tsv")))) {
            List<String> cols=table.getHeaderNames();
            int tail=cols.get(cols.size()-1).equals("nan")?3:2;
            int n=cols.size()-tail;
            if (n<4 || !cols.subList(0,3).equals(KEYS)
                    || !cols.subList(n,n+2).equals(List.of("background","infeasible"))
                    || cols.subList(3,n).stream().anyMatch(k->SPECIAL.contains(k)||k.isBlank()))
                throw new IOException("Use spot,x,y, target columns, background,infeasible and optional final nan");
            writer.printRecord("spot","x","y","winner","probability","status","accepted");
            for (CSVRecord row:table) {
                String id=field(row,"spot"),x=field(row,"x"),y=field(row,"y");
                number(x,"x");
                number(y,"y");
                if (!seen.add(id)) throw new IOException("Duplicate spot at row "+row.getRecordNumber());
                double sum=0,best=-1;
                int index=-1;
                for (int i=3;i<cols.size();i++) {
                    double p=number(field(row,cols.get(i)),"posterior");
                    if (p<0 || p>1) throw new IOException("Out-of-range posterior at row "+row.getRecordNumber());
                    if (i==cols.size()-1 && tail==3 && p!=0 && p!=1)
                        throw new IOException("The upstream nan class must be a binary indicator");
                    sum+=p;
                    if (p>best) { index=i; best=p; }
                }
                if (Math.abs(sum-1)>1e-5)
                    throw new IOException("Posterior must sum to one at row "+row.getRecordNumber());
                String label=cols.get(index);
                boolean pass=index<n && best>threshold;
                String status=index>=n?label:(pass?"accepted":"below_or_equal");
                if (pass) accepted++;
                if (index>=n) special++;
                if (status.equals("nan")) nan++;
                writer.printRecord(id,x,y,label,Double.toString(best),status,pass);
            }
            m.put("target_count",n-3);
        }
        if (seen.isEmpty()) throw new IOException("No spot rows");
        m.put("spots",seen.size());
        m.put("accepted",accepted);
        m.put("special_class_winners",special);
        m.put("undefined_spots",nan);
        if (nan>0) warnings.add(nan+" upstream nan classifications. Review intensities and normalization before analysis.");
        if (accepted==0) warnings.add("No target passed the threshold. Inspect the codebook, classes and probabilities.");
    }

    private static final String ENGINE="""
        import csv
        import hashlib
        import importlib.metadata as meta
        import importlib.util
        import os
        from pathlib import Path
        import sys
        os.environ.update(CUDA_VISIBLE_DEVICES="-1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",
                          OPENBLAS_NUM_THREADS="1",MKL_THREADING_LAYER="SEQUENTIAL")
        try:
            import numpy as np
            import torch
            import pyro
            import pandas
            import tqdm
        except (ImportError,OSError) as error:
            print("Missing or incompatible runtime",error,flush=True)
            sys.exit(3)

        def check(ok,message):
            if not ok:
                raise ValueError(message)

        decoder,checksum,spots,codes,seed=sys.argv[1:]
        source=Path(decoder).read_bytes()
        check(hashlib.sha256(source).hexdigest()==checksum,"Unexpected decoder source")
        check(not torch.cuda.is_available(),"Run CPU-only. Check CUDA_VISIBLE_DEVICES.")
        if not pyro.__version__.startswith("1"):
            print("Install the pinned pyro-ppl release",flush=True)
            sys.exit(3)
        spec=importlib.util.spec_from_file_location("postcode_source",decoder)
        check(spec is not None,"Supply decoding_functions.py")
        original=importlib.util.module_from_spec(spec)
        exec(compile(source,decoder,"exec"),original.__dict__)

        def records(path):
            with open(path,"r",encoding="utf-8-sig",newline="") as stream:
                lines=csv.reader(stream,delimiter="\\t",strict=True)
                header=next(lines,[])
                check(header and len(header)==len(set(header)) and all(x.strip()==x and x for x in header),
                      "Check for empty, padded or repeated column names")
                yield header
                for i,row in enumerate(lines,2):
                    check(len(row)==len(header),"Check table width at row "+str(i))
                    yield row

        inp=records(codes)
        header=next(inp)
        R=len(header)-1
        check(R>=1 and header==["name"]+["r"+str(i+1) for i in range(R)],"Expected name,r1,r2,...")
        inp_spots=records(spots)
        fields=next(inp_spots)
        C=(len(fields)-3)//R
        check(C>=2 and fields==["spot","x","y"]+["r%dc%d"%(i+1,j+1) for i in range(R) for j in range(C)],
              "Expected spot,x,y then complete round-major r1c1,r1c2,... columns with at least two channels")
        classes=[]
        patterns=[]
        seen=set()
        for row in inp:
            label=row[0]
            check(label.strip()==label and label and label not in {"background","infeasible","nan","spot","x","y"}
                  and not any(ch in label for ch in "\\r\\n\\t") and label not in classes,
                  "Check for duplicate, empty or reserved target names")
            choices=tuple(map(int,row[1:]))
            check(all(1<=v<=C for v in choices) and choices not in seen,
                  "Use a unique valid one-based channel pattern per target")
            classes.append(label)
            patterns.append(choices)
            seen.add(choices)
        K=len(classes)
        check(0<K<C**R,"Provide a nonempty codebook with at least one unused pattern for the infeasible class")
        ids=[]
        values=[]
        seen.clear()
        for i,row in enumerate(inp_spots,2):
            check(row[0].strip()==row[0] and row[0] and row[0] not in seen and not any(ch in row[0] for ch in "\\r\\n\\t"),
                  "Check spot identifier at row "+str(i))
            check(np.isfinite(np.array(row[1:3],dtype=float)).all(),"Check coordinates at row "+str(i))
            seen.add(row[0])
            ids.append(row[:3])
            values.append([float(v) for v in row[3:]])
        N=len(ids)
        check(N>=2,"Supply at least two measured spots")
        data=np.asarray(values,dtype=np.float32)
        del values
        check(np.isfinite(data).all(),"Use finite intensities representable in float32")
        keep=(data<np.percentile(data,99.95,axis=0)).all(axis=1)
        check(keep.sum()>=2 and np.all(np.ptp(data[keep],axis=0)>0),
              "After original 99.95th percentile trimming check the number of spots and constant channels")
        matrix=data.reshape(N,R,C).transpose(0,2,1)
        color=original.barcodes_01_from_channels(np.asarray(patterns),C,R)
        out=original.decoding_function(matrix,color,print_training_progress=False,set_seed=int(seed))
        p=out["class_probs"]
        names=classes+["background","infeasible"]
        if p.shape[1]==K+3:
            names.append("nan")
        check(p.shape==(N,len(names)) and np.isfinite(p).all(),"Invalid posterior table")
        check(out["class_ind"]["bkg"]==K and out["class_ind"]["inf"]==K+1,"Unexpected posterior order")

        with open("posterior.tsv","w",newline="",encoding="utf8") as f:
            t=csv.writer(f,delimiter="\\t",lineterminator="\\n")
            t.writerow(["spot","x","y"]+names)
            for key,row in zip(ids,p):
                t.writerow(key+[str(x) for x in row])
        with open("fit.tsv","w",newline="",encoding="utf8") as f:
            t=csv.writer(f,delimiter="\\t",lineterminator="\\n")
            t.writerow(["iteration","loss"])
            for i,loss in enumerate(out["params"]["losses"],1):
                check(np.isfinite(loss),"Nonfinite objective value")
                t.writerow([i,loss])
        with open("normalization.tsv","w",newline="",encoding="utf8") as f:
            t=csv.writer(f,delimiter="\\t",lineterminator="\\n")
            t.writerow(["field","log_add","log_mean","log_std"])
            arrays=[out["norm_const"][key].detach().numpy().reshape(-1)
                    for key in ("log_add","data_log_mean","data_log_std")]
            check(np.isfinite(arrays).all(),"Invalid model normalization")
            for key,row in zip(fields[3:],zip(*arrays)):
                t.writerow([key,*row])
        with open("runtime.tsv","w",newline="",encoding="utf8") as f:
            t=csv.writer(f,delimiter="\\t",lineterminator="\\n")
            t.writerow(["field","value"])
            for name,value in [("Python",sys.version.split()[0]),("channels",C),("rounds",R),
                               ("targets",K),("training_spots",int(keep.sum())),("scored_spots",N),
                               ("device","cpu")]:
                t.writerow([name,value])
            for key in ("numpy","pandas","pyro-ppl","pyro-api","torch","opt-einsum","tqdm"):
                t.writerow([key,meta.version(key)])
        """;
}
