/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R027 supervised cell annotation with the original TOSICA 1.0.0 functions and Java scoring. */
final class TosicaCli {
    private TosicaCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    tosica benchmark --reference train.h5ad --query test.h5ad --pathways FILE.gmt --python EXE --out NEW
                      Optional --label Celltype --study COLUMN --epochs 3 --checkpoint 0 --cutoff 0.1 --timeout 3600
                      Supply prepared human expression in X and separate reference and labeled query cells.
                      Trains a fresh TOSICA 1.0.0 model on CPU and scores query labels by study.
                    tosica metrics --input predictions.tsv --out NEW
                      Java only. Tab-separated cell_id, study, truth, prediction. Unknown counts as a missed label.
                    Review WARNINGS.md. SKIP3 missing prerequisite. FAIL2 invalid data or execution.
                    See docs/literature/tosica.md for the source revision, input contract and checkpoint choice.""");
            return 0;
        }
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),switch(args[0]) {
                case "benchmark" -> Set.of("reference","query","pathways","python","label","study","epochs",
                        "checkpoint","cutoff","timeout","out");
                case "metrics" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Choose benchmark or metrics");
            });
            return VariantScoreAnalysis.execute("tosica",args[0],options,out,err,(dir,m,w)->{
                if (args[0].equals("benchmark")) benchmark(options,dir,m,w);
                else {
                    var table=input(options,"input");
                    score(table.path(),dir,m,w,false);
                    table.check();
                    m.put("input_sha256",table.sha256());
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See tosica --help.");
            return 2;
        }
    }

    private static String clean(String text,String what) throws IOException {
        if (text.isBlank() || !text.equals(text.strip()) || text.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check empty, padded or multiline "+what);
        return text;
    }

    private record Cell(String study,String id) {}
    private record Pair(String truth,String prediction) {}
    private static final class Counts {
        final Map<String,Integer> actual=new TreeMap<>(),predicted=new TreeMap<>();
        final Map<Pair,Integer> pairs=new LinkedHashMap<>();
        int total,matched;
        void add(String truth,String guess) {
            actual.merge(truth,1,Integer::sum);
            predicted.merge(guess,1,Integer::sum);
            pairs.merge(new Pair(truth,guess),1,Integer::sum);
            total++;
            if (truth.equals(guess)) matched++;
        }
    }

    private static void score(Path path,Path dir,Map<String,Object> m,List<String>w,boolean generated) throws IOException {
        var groups=new LinkedHashMap<String,Counts>();
        var keys=new HashSet<Cell>();
        int unknown=0;
        try (var rows=open(path,"cell_id","study","truth","prediction")) {
            for (var row:rows) {
                if (!row.isConsistent()) throw new IOException("Ragged prediction row "+row.getRecordNumber());
                String id=clean(row.get("cell_id"),"cell_id"),study=clean(row.get("study"),"study");
                if (!keys.add(new Cell(study,id))) throw new IOException("Duplicate cell_id in a study");
                String truth=clean(row.get("truth"),"truth"),guess=clean(row.get("prediction"),"prediction");
                if ("Unknown".equals(truth)) throw new IOException("Reserve Unknown for unassigned predictions");
                if ("Unknown".equals(guess)) unknown++;
                if (generated) {
                    double prob=Double.parseDouble(row.get("probability"));
                    if (!(prob>=0 && prob<=1)) throw new IOException("Invalid TOSICA probability");
                }
                groups.computeIfAbsent(study,k->new Counts()).add(truth,guess);
            }
        }
        if (keys.isEmpty()) throw new IOException("Supply labeled query cells");
        try (var stats=output(dir,"metrics.tsv","study","cell_type","support","predicted","tp","fp","fn","precision","recall","f1");
             var confusion=output(dir,"confusion.tsv","study","truth","prediction","n");
             var summary=output(dir,"accuracy.tsv","study","cells","matched","accuracy","unknown")) {
            for (var entry:groups.entrySet()) {
                String study=entry.getKey();
                Counts c=entry.getValue();
                summary.printRecord(study,c.total,c.matched,c.matched/(double)c.total,c.predicted.getOrDefault("Unknown",0));
                for (var pair:c.pairs.entrySet())
                    confusion.printRecord(study,pair.getKey().truth,pair.getKey().prediction,pair.getValue());
                for (var level:c.actual.entrySet()) {
                    String label=level.getKey();
                    int n=level.getValue(),pred=c.predicted.getOrDefault(label,0),tp=c.pairs.getOrDefault(new Pair(label,label),0);
                    stats.printRecord(study,label,n,pred,tp,pred-tp,n-tp,pred==0?"NA":tp/(double)pred,tp/(double)n,2.0*tp/(n+(double)pred));
                }
            }
        }
        m.put("cells",keys.size());m.put("studies",groups.size());m.put("unknown",unknown);
        if (unknown>0) w.add(unknown+" Unknown predictions count as misses. Review the probability cutoff before comparing methods.");
        w.add("F1 is reported per observed truth label within each study. Precision is NA when no cell is assigned that label. Inspect confusion.tsv for additional predicted labels.");
    }

    private static void benchmark(Map<String,String> o,Path dir,Map<String,Object> m,List<String>w) throws Exception {
        var ref=input(o,"reference");var query=input(o,"query");var gmt=input(o,"pathways");
        if (ref.sha256().equals(query.sha256())) throw new IOException("Use a held-out query distinct from the training file");
        if (!gmt.path().getFileName().toString().endsWith(".gmt")) throw new IOException("Use a .gmt pathway table");
        int epochs=FollowupSupport.integer(o,"epochs",3,1,10000);
        int checkpoint=FollowupSupport.integer(o,"checkpoint",0,0,epochs-1);
        int timeout=FollowupSupport.integer(o,"timeout",3600,1,604800);
        double cutoff=FollowupSupport.number(o,"cutoff",0.1);
        if (!(cutoff>=0 && cutoff<=1)) throw new IOException("Use a cutoff from 0 to 1");
        String label=clean(o.getOrDefault("label","Celltype"),"label column");
        String study=o.containsKey("study")?clean(o.get("study"),"study column"):"";
        if (label.equals(study)) throw new IOException("Use a separate study column");
        var exe=Path.of(FollowupSupport.required(o,"python")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe))
            throw new VariantScoreAnalysis.Unavailable("Supply --python pointing to the documented TOSICA environment");
        Path scratch=Files.createDirectory(dir.resolve("fit"));
        Files.writeString(scratch.resolve("train_predict.py"),PYTHON);
        FollowupSupport.process(List.of(exe.toString(),"-I","-B","-X","utf8","train_predict.py",ref.path().toString(),
                query.path().toString(),gmt.path().toString(),label,study,Integer.toString(epochs),
                Integer.toString(checkpoint),Double.toString(cutoff)),scratch,timeout);
        if (Files.isRegularFile(scratch.resolve("missing")))
            throw new VariantScoreAnalysis.Unavailable(Files.readString(scratch.resolve("missing")));
        ref.check();query.check();gmt.check();
        Path predictions=dir.resolve("predictions.tsv");
        if (!Files.isRegularFile(scratch.resolve("predictions.tsv")) || !Files.isRegularFile(scratch.resolve("fit.tsv")))
            throw new IOException("No TOSICA output. Verify the Python executable and runtime");
        Files.move(scratch.resolve("predictions.tsv"),predictions);
        Files.move(scratch.resolve("fit.tsv"),dir.resolve("fit.tsv"));
        score(predictions,dir,m,w,true);
        m.put("reference_sha256",ref.sha256());m.put("query_sha256",query.sha256());m.put("pathways_sha256",gmt.sha256());
        m.put("epochs",epochs);m.put("checkpoint",checkpoint);m.put("cutoff",cutoff);m.put("tosica","1.0.0");
        w.add("The tutorial trains three epochs and reads the first saved model. This run uses zero-based checkpoint "+checkpoint+" of "+epochs+" epochs. The R027 checkpoint is unspecified.");
        w.add("TOSICA 1.0.0 balances by resampling and uses the full balanced array for both internal loaders. Judge accuracy only on independent query profiles. Verify separation of donors and studies.");
        w.add("Expression and labels are taken as supplied. Review gene identifiers, ontology mappings and fit.tsv. The reported softmax score is not a calibrated probability of cell identity.");
        FollowupSupport.removeTree(scratch);
    }

    private static final String PYTHON="""
            import csv, hashlib, importlib.metadata as md, os, sys
            from pathlib import Path
            work = Path.cwd()
            for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS']:
                os.environ[key] = '1'
            for key in ['TMPDIR','TEMP','TMP','MPLCONFIGDIR','NUMBA_CACHE_DIR','TORCH_HOME','XDG_CACHE_HOME']:
                os.environ[key] = str(work)
            os.environ['CUDA_VISIBLE_DEVICES']=''
            def skip(reason):
                Path('missing').write_text(str(reason)+'. Install the documented TOSICA CPU environment if permitted, otherwise skip benchmark.',encoding='utf-8')
                sys.exit(0)
            def check(ok,message):
                if not ok:
                    raise ValueError(message)
            hashes={
                'customized_linear.py':'21068f84e6f9ceb8619455951f4172a6af684cd23818925dcffb1ca86317badb',
                'pre.py':'2c6e789ece672d812dbade5ecd5cbd4bf9a52431ce69cd57586b29ec07c25da7',
                'TOSICA_model.py':'ca36148d421379c6298558ed9a918151a954a61bcecf11765f726ea486851781',
                'train.py':'d26177704d4a7da3e7ae1d3a320c351f4e22840d2ffb3247003f29f5f744c9a3',
                '__init__.py':'ae619a3fd6f27ca3bab152caeab0fabe32f49a179a4cab2ae8f522311d54baf9',
            }
            try:
                dist=md.distribution('TOSICA')
                check(dist.version=='1.0.0','Install the pinned TOSICA 1.0.0 tag')
                folder=Path(dist.locate_file('TOSICA'))
                for name,h in hashes.items():
                    check((folder/name).is_file() and hashlib.sha256((folder/name).read_bytes()).hexdigest()==h,
                          'TOSICA source differs from the 1.0.0 tag in '+name)
                import numpy as np, pandas as pd, anndata as ad, torch, TOSICA
                import scipy.sparse as sparse
                check(Path(TOSICA.__file__).resolve()==(folder/'__init__.py').resolve(),'Conflicting TOSICA installations')
            except (ImportError, OSError) as e:
                skip(e)
            torch.set_num_threads(1)
            ref_path,query_path,gmt,label,study,epochs,checkpoint,cutoff=sys.argv[1:]
            reference=ad.read_h5ad(ref_path)
            query=ad.read_h5ad(query_path)
            def texts(values):
                check(not pd.isna(values).any(),'Missing cell, label or study')
                seq=list(map(str,values))
                check(all(t and t.strip()==t and all(ord(c)>=32 for c in t) for t in seq),'Empty, padded or multiline label, gene, cell or study')
                return seq
            def profile(a):
                check(a.obs_names.is_unique and a.var_names.is_unique,'Duplicated cell or gene identifier')
                check(a.n_obs>=2 and a.n_vars>=5,'Need two or more cells and at least five genes per matrix')
                check(label in a.obs and a.X is not None,'Missing expression in X or requested label column')
                texts(a.obs_names)
                texts(a.var_names)
                vals=texts(a.obs[label])
                check('Unknown' not in vals,'Reserve Unknown for low-confidence predictions')
                return vals
            def dense(x):
                z=(x.toarray() if sparse.issparse(x) else np.asarray(x)).astype(np.float32)
                check(np.isfinite(z).all(),'Nonfinite expression in the selected genes')
                return z
            training,truth=profile(reference),profile(query)
            if study:
                check(study in query.obs,'Missing query study column')
                studies=texts(query.obs[study])
            else:
                studies=['all']*query.n_obs
            counts=pd.Series(training).value_counts()
            check(len(counts)>=2 and len(counts)*counts.max()>=8,'Need two classes and at least one balanced batch of eight')
            check(not set(reference.obs_names).intersection(query.obs_names),'Overlapping reference and query cell IDs. Qualify IDs by dataset before running.')
            check(reference.var_names.isin(query.var_names).all(),'Missing reference genes in query. Align the panels explicitly.')
            check('Celltype' not in reference.var_names,'Celltype collides with the internal label column')
            with open(gmt,encoding='utf-8') as f:
                used=set()
                genes=set(reference.var_names)
                valid=0
                for line in f:
                    fields=line.strip().split('\\t')
                    check(len(fields)>=3 and fields[0] and fields[0] not in used and fields[0]!='node 0','Invalid or duplicate GMT pathway')
                    used.add(fields[0])
                    if len(fields)<=302 and len(genes.intersection(fields[2:]))>=5:
                        valid+=1
                check(valid>0,'No GMT pathway passes the source size and overlap filters')
            reference.obs=pd.DataFrame({'Celltype':training},index=reference.obs_names)
            reference.X=dense(reference.X)
            TOSICA.train(reference,gmt_path=gmt,label_name='Celltype',epochs=int(epochs))
            dictionary=pd.read_csv('label_dictionary.csv',index_col=0)
            check(dictionary.Celltype.tolist()==sorted(set(training)),'TOSICA CSV conversion changes class names. Use explicit nonnumeric names.')
            weights=list(work.glob('weights*/model-'+checkpoint+'.pth'))
            check(len(weights)==1,'Expected one newly fitted checkpoint')
            with open('predictions.tsv','w',newline='',encoding='utf-8') as stream:
                writer=csv.writer(stream,delimiter='\\t')
                writer.writerow(['cell_id','study','truth','prediction','probability'])
                start=0
                while start<query.n_obs:
                    end=min(query.n_obs,start+10000)
                    if query.n_obs-end==1:
                        end-=1
                    cells=query[start:end,reference.var_names]
                    x=ad.AnnData(dense(cells.X),var=pd.DataFrame(index=reference.var_names))
                    result=TOSICA.pre(x,model_weight_path=str(weights[0]),cutoff=float(cutoff))
                    check(result.n_obs==end-start and result.obs_names.equals(x.obs_names),'Query order or number changed')
                    for i,(guess,prob) in enumerate(zip(result.obs.Prediction,result.obs.Probability),start):
                        check(guess in counts or guess=='Unknown','Invalid class returned by TOSICA')
                        writer.writerow([query.obs_names[i],studies[i],truth[i],guess,str(float(prob))])
                    start=end
            with open('fit.tsv','w',encoding='utf-8',newline='') as f:
                w=csv.writer(f,delimiter='\\t')
                w.writerow(['reference','query','genes','query_extra_genes','classes','tokens','epochs','checkpoint','cutoff','torch','tosica'])
                w.writerow([reference.n_obs,query.n_obs,reference.n_vars,query.n_vars-reference.n_vars,len(counts),
                            np.load('mask.npy',allow_pickle=False).shape[1],epochs,checkpoint,cutoff,torch.__version__,TOSICA.__version__])
            """;
}
