/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import com.google.gson.Gson;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** XGBoost on complete numeric tables. Only aliases leave Java. */
final class BoostModelCli {
    private BoostModelCli() {}
    private static final String HELP="""
            boost-model fit --input TRAIN --out NEW [--predict EXTERNAL] [--trees 100]
              [--split sklearn|native] [--test-fraction 0.2] [--positive LABEL]
            boost-model balanced --input TRAIN --positive LABEL --ratio N --out NEW
              [--folds 5] [--repeats 10] [--trees 200] [--predict EXTERNAL]
            boost-model tune --input MATCHED --positive LABEL --out NEW
              Compare 50/100/200/300 trees by training AUROC only on pre-matched rows.
            All fits require Python with XGBoost, NumPy, scipy and scikit-learn.
              [--python python] [--seed 42] [--timeout 1800]
              Use id, response and finite numeric predictors in TSV. External rows omit response.
              Identify the positive label for binary data. Check the class key in labels.tsv.
            boost-model report --input REPORT.csv --out NEW
              Java consistency checks for a classification report without support counts.
            Read WARNINGS.md. SKIP3 means restore inputs or install the named runtime if permitted.
            FAIL2 means check data, options and fit diagnostics. Retry in a new directory.
            See docs/literature/boost-model.md.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var keys=new HashSet<>(Set.of("input","out"));
            if (!mode.equals("report")) keys.addAll(List.of("positive","seed","python","timeout"));
            switch (mode) {
                case "fit" -> keys.addAll(List.of("predict","trees","test-fraction","split"));
                case "balanced" -> keys.addAll(List.of("predict","trees","folds","repeats","ratio"));
                case "report","tune" -> { }
                default -> throw new IllegalArgumentException("Choose fit, balanced, tune or report");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("boost-model",mode,opts,out,err,(dir,meta,warnings)->{
                Pin pin=input(opts,"input");
                meta.put("input_sha256",pin.sha256());
                if (mode.equals("report")) BoostReport.evaluate(pin.path(),dir,meta,warnings);
                else fit(mode,pin.path(),dir,opts,meta,warnings);
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See boost-model --help.");
            return 2;
        }
    }

    record Job(int repeat,int fold,int member,int trees,int[] train,int[] test,boolean external) {}
    record Request(String mode,int seed,int[] codes,List<Job> jobs) {}

    static List<String> levels(ForestTable.Data data,String positive) throws IOException {
        var labels=new ArrayList<>(data.levels());
        if (labels.size()==2) {
            if (positive==null || !labels.remove(positive))
                throw new IOException("Specify --positive with an observed binary response");
            labels.add(positive);
        } else {
            if (positive!=null) throw new IOException("Use --positive only for binary responses");
            Collections.sort(labels);
        }
        return labels;
    }

    private static int[] indices(String s) {
        return Arrays.stream(s.split(",",-1)).mapToInt(Integer::parseInt).toArray();
    }

    static BoostPlan.Split checkedSplit(List<String> rows,int[] y,int classes,double fraction) throws IOException {
        if (rows.size()!=2) throw new IOException("Expected train and test indices");
        int[] train=indices(rows.get(0)),test=indices(rows.get(1));
        if (test.length!=Math.ceil(y.length*fraction) || test.length+train.length!=y.length)
            throw new IOException("Unexpected held-out count");
        boolean[] seen=new boolean[y.length];
        for (int[] part:List.of(train,test)) {
            var present=new BitSet();
            for (int i:part) {
                if (i<0 || i>=y.length || seen[i]) throw new IOException("Overlapping, repeated or invalid split index");
                seen[i]=true;
                present.set(y[i]);
            }
            if (present.cardinality()!=classes)
                throw new IOException("Each partition must contain all classes. Increase class counts or adjust --test-fraction");
        }
        return new BoostPlan.Split(1,1,1,train,test);
    }

    private static void runWorker(Path temp,Map<String,String> opts,List<String> warnings,String... args) throws Exception {
        String py=opts.getOrDefault("python","python");
        if (py.contains("/") || py.contains("\\")) py=Path.of(py).toAbsolutePath().toString();
        var cmd=new ArrayList<>(List.of(py,"-I","-B","fit.py"));
        cmd.addAll(List.of(args));
        Path log=temp.resolve("worker.log");
        int code=process(cmd,log,temp,FollowupSupport.integer(opts,"timeout",1800,1,Integer.MAX_VALUE));
        if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (code!=0) throw new IOException("Classifier exited "+code+". "+diagnostic(log));
        if (Files.size(log)>0) warnings.add("Check the Python runtime messages. "+diagnostic(log));
    }

    private static void fit(String mode,Path train,Path dir,Map<String,String> opts,Map<String,Object> meta,
                            List<String> warnings) throws Exception {
        Pin pred=opts.containsKey("predict")?input(opts,"predict"):null;
        if (pred!=null) meta.put("predict_sha256",pred.sha256());
        Path temp=Files.createDirectory(dir.resolve("run"));
        var data=ForestTable.prepare(train,pred==null?null:pred.path(),temp,true);
        var labels=levels(data,opts.get("positive"));
        int[] codes=data.levels().stream().mapToInt(labels::indexOf).toArray();
        int[] y=data.responses().stream().mapToInt(labels::indexOf).toArray();
        int seed=FollowupSupport.integer(opts,"seed",42,0,Integer.MAX_VALUE);
        int trees=FollowupSupport.integer(opts,"trees",mode.equals("fit")?100:200,1,100000);
        if (!mode.equals("fit") && labels.size()!=2)
            throw new IOException("Supply two classes and --positive for "+mode);
        Path script=temp.resolve("fit.py");
        try (var resource=BoostModelCli.class.getResourceAsStream("/org/jlinalg/boost-model/fit.py")) {
            if (resource==null) throw new IOException("Restore the JAR with the boost-model Python worker");
            Files.copy(resource,script);
        }
        var hashes=new LinkedHashMap<String,String>();
        for (String name:List.of("train.tsv","predict.tsv","fit.py"))
            if (Files.exists(temp.resolve(name))) hashes.put(name,FollowupSupport.hash(temp.resolve(name)));
        var jobs=new ArrayList<Job>();
        if (mode.equals("tune")) {
            if (Arrays.stream(y).sum()*2L!=y.length)
                throw new IOException("Supply equal class counts in a pre-matched tuning table");
            int[] all=java.util.stream.IntStream.range(0,y.length).toArray();
            for (int size:new int[]{50,100,200,300})
                jobs.add(new Job(1,1,1,size,all,all,false));
            warnings.add("TRAINING AUROC ONLY. Supply matched rows and evaluate the selected tree count on independent data.");
        } else if (mode.equals("fit")) {
            double f=number(opts.getOrDefault("test-fraction","0.2"),"test fraction");
            if (!(f>0 && f<1)) throw new IOException("Choose --test-fraction strictly between 0 and 1");
            String split=opts.getOrDefault("split","sklearn");
            BoostPlan.Split s;
            if (split.equals("native")) {
                s=BoostPlan.holdout(y,f,seed).get(0);
                warnings.add("Native stratification uses Java sampling with at least one row per class per partition. Check split.tsv before comparing runs.");
            } else if (split.equals("sklearn")) {
                runWorker(temp,opts,warnings,"split",Integer.toString(seed),Double.toString(f),
                        String.join(",",Arrays.stream(codes).mapToObj(Integer::toString).toList()));
                s=checkedSplit(Files.readAllLines(temp.resolve("indices.txt")),y,labels.size(),f);
            } else throw new IOException("Choose sklearn or native for --split");
            jobs.add(new Job(1,1,1,trees,s.train(),s.test(),pred!=null));
            meta.put("split",split);
            meta.put("requested_test_fraction",f);
        } else {
            if (!opts.containsKey("ratio")) throw new IOException("Specify --ratio as the number of negative blocks");
            int ratio=positive(opts.get("ratio"),"ratio");
            int folds=FollowupSupport.integer(opts,"folds",5,2,Integer.MAX_VALUE);
            int repeats=FollowupSupport.integer(opts,"repeats",10,1,Integer.MAX_VALUE);
            var plan=BoostPlan.balanced(y,1,folds,repeats,ratio,seed);
            var sampled=new BitSet();
            for (var s:plan) {
                int[] test=s.test();
                jobs.add(new Job(s.repeat(),s.fold(),s.member(),trees,s.train(),test,false));
                if (pred==null) continue;
                if (s.member()==1) for (int i:test) sampled.set(i);
                if (s.fold()==folds && s.member()==ratio) {
                    jobs.add(new Job(s.repeat(),0,0,trees,sampled.stream().toArray(),new int[0],true));
                    sampled.clear();
                }
            }
            meta.put("ratio",ratio);
            meta.put("folds",folds);
            meta.put("repeats",repeats);
            warnings.add("Validation averages member scores, then fold scores, then takes the median across repeats. Check the chosen sampling ratio and upstream selection.");
        }
        var request=new Request(mode,seed,codes,jobs);
        try (var stream=Files.newBufferedWriter(temp.resolve("request.json"))) {
            new Gson().toJson(request,stream);
        }
        hashes.put("request.json",FollowupSupport.hash(temp.resolve("request.json")));
        meta.put("worker_inputs",hashes);
        meta.put("seed",seed);
        meta.put("features",data.features().size());
        meta.put("models",jobs.size());
        runWorker(temp,opts,warnings);
        try {
            for (var e:hashes.entrySet())
                if (!FollowupSupport.hash(temp.resolve(e.getKey())).equals(e.getValue()))
                    throw new IOException("Staged inputs changed during model fitting");
            BoostResults.accept(temp,dir,request,data,labels,y,warnings);
        } catch (NoSuchFileException e) {
            throw new IOException("Missing classifier outputs. Check Python and package installation",e);
        }
        if (pred!=null) pred.check();
        FollowupSupport.removeTree(temp);
    }
}
