/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import com.google.gson.Gson;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Explicit, local random forests and match-count tests. */
final class ForestModelCli {
    private ForestModelCli() {}
    private static final String HELP="""
            forest-model fit --input train.tsv --task classification|regression --out NEW
              [--predict external.tsv] [--engine rf|caret] [--trees 500] [--mtry N[,N...]]
              [--validation none|cv|ordered|holdout] [--folds 10] [--repeats 1]
              [--train-fraction 0.7] [--features N] [--balanced true|false]
              [--inner-folds 3] [--inner-repeats 2] [--positive LABEL] [--threshold P]
              [--seed 42] [--rscript Rscript] [--timeout 1800]
              Train on id, response and numeric predictors. External rows omit response.
              Requires R with randomForest and jsonlite, plus caret for --engine caret.
            forest-model matches --input counts.tsv --out NEW
              Java upper-tail binomial tests with BH adjustment for id, trials, matches, probability.
            Read WARNINGS.md. SKIP3 means restore an input or install the named dependency if permitted.
            FAIL2 means check inputs, options and fit diagnostics. Retry in a new output directory.
            See docs/literature/forest-model.md.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var keys=switch (mode) {
                case "fit" -> Set.of("input","task","predict","engine","trees","mtry","validation","folds",
                        "repeats","train-fraction","features","balanced","inner-folds","inner-repeats",
                        "positive","threshold","seed","rscript","timeout","out");
                case "matches" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Choose fit or matches");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("forest-model",mode,opts,out,err,(dir,meta,warnings)->{
                Pin pin=input(opts,"input");
                meta.put("input_sha256",pin.sha256());
                if (mode.equals("fit")) fit(pin.path(),dir,opts,meta,warnings);
                else ForestMatches.evaluate(pin.path(),dir,meta,warnings);
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See forest-model --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts,String key,String... choices) throws IOException {
        String v=opts.getOrDefault(key,choices[0]);
        if (!List.of(choices).contains(v)) throw new IOException("Choose --"+key+" from "+String.join(", ",choices));
        return v;
    }

    record Request(int rows,int classes,String engine,int trees,List<Integer> mtry,
                   int inner,int innerRepeats,boolean balanced,List<ForestResampling.Split> plan) {}
    static Request configure(ForestTable.Data d,Map<String,String> opts) throws IOException {
        boolean classification=!d.levels().isEmpty();
        String engine=choice(opts,"engine","rf","caret");
        String validation=choice(opts,"validation","none","cv","ordered","holdout");
        boolean cv=validation.equals("cv") || validation.equals("ordered");
        if (!cv && opts.containsKey("folds")) throw new IOException("Use --folds with cv or ordered");
        if (validation.equals("none") && (opts.containsKey("repeats") || d.external().isEmpty()))
            throw new IOException("Supply --predict or select validation. Repeats require an outer validation method");
        if (!validation.equals("holdout") && opts.containsKey("train-fraction"))
            throw new IOException("Use --train-fraction with holdout");
        double fraction=number(opts.getOrDefault("train-fraction","0.7"),"training fraction");
        int folds=FollowupSupport.integer(opts,"folds",10,2,Integer.MAX_VALUE);
        int repeats=FollowupSupport.integer(opts,"repeats",1,1,Integer.MAX_VALUE);
        int seed=FollowupSupport.integer(opts,"seed",42,1,Integer.MAX_VALUE);
        int trees=FollowupSupport.integer(opts,"trees",500,1,Integer.MAX_VALUE);
        int p=d.features().size();
        int count=FollowupSupport.integer(opts,"features",p,1,p);
        boolean balanced=choice(opts,"balanced","false","true").equals("true");
        if (balanced && (!classification || !engine.equals("rf")))
            throw new IOException("Use balanced sampling with --engine rf and classification");
        if (opts.containsKey("positive") && !d.levels().contains(opts.get("positive")))
            throw new IOException("Choose an observed classification label for --positive");
        if (opts.containsKey("threshold")) {
            if (!opts.containsKey("positive")) throw new IOException("Specify --positive for --threshold");
            ForestResults.voteCutoff(opts.get("threshold"),trees);
        }
        int usual=classification ? (int)Math.sqrt(count) : Math.max(1,count/3);
        var grid=new TreeSet<Integer>();
        for (String token:opts.getOrDefault("mtry",Integer.toString(usual)).split(",",-1)) {
            int m=positive(token,"mtry");
            if (m>count || !grid.add(m)) throw new IOException("Use unique mtry values within the selected predictor count");
        }
        if (grid.size()>1 && !engine.equals("caret")) throw new IOException("Choose --engine caret to tune mtry");
        if (grid.size()==1 && (opts.containsKey("inner-folds") || opts.containsKey("inner-repeats")))
            throw new IOException("Use inner resampling with a multi-value --mtry grid");
        int inner=FollowupSupport.integer(opts,"inner-folds",3,2,Integer.MAX_VALUE);
        int innerRepeats=FollowupSupport.integer(opts,"inner-repeats",2,1,Integer.MAX_VALUE);
        var plan=ForestResampling.plan(d.responses(),classification,p,count,validation,folds,repeats,fraction,seed);
        if (grid.size()>1 && plan.stream().anyMatch(s->d.ids().size()-s.test().size()<inner))
            throw new IOException("Reduce --inner-folds to fit every training set");
        return new Request(d.ids().size(),d.levels().size(),engine,trees,List.copyOf(grid),inner,innerRepeats,balanced,plan);
    }
    private static void fit(Path train,Path dir,Map<String,String> opts,Map<String,Object> meta,
                            List<String> warnings) throws Exception {
        FollowupSupport.required(opts,"task");
        boolean classification=choice(opts,"task","classification","regression").equals("classification");
        Pin pred=opts.containsKey("predict")?input(opts,"predict"):null;
        if (pred!=null) meta.put("predict_sha256",pred.sha256());
        Path temp=Files.createDirectory(dir.resolve("run"));
        var data=ForestTable.prepare(train,pred==null?null:pred.path(),temp,classification);
        var request=configure(data,opts);
        Path script=temp.resolve("fit.R"),log=temp.resolve("worker.log");
        try (var resource=ForestModelCli.class.getResourceAsStream("/org/jlinalg/forest-model/fit.R")) {
            if (resource==null) throw new IOException("Restore the JAR with the forest-model R worker");
            Files.copy(resource,script);
        }
        Files.writeString(temp.resolve("request.json"),new Gson().toJson(request));
        var hashes=new LinkedHashMap<String,String>();
        for (String name:List.of("train.tsv","predict.tsv","request.json","fit.R"))
            if (Files.exists(temp.resolve(name))) hashes.put(name,FollowupSupport.hash(temp.resolve(name)));
        meta.put("worker_inputs",hashes);
        meta.put("validation",opts.getOrDefault("validation","none"));
        meta.put("features",data.features().size());
        meta.put("seed",opts.getOrDefault("seed","42"));
        meta.put("sampling",request.balanced()?"smallest class per tree":"ordinary bootstrap");
        meta.put("engine",request.engine());
        meta.put("grid",request.mtry());
        if (request.mtry().size()>1) {
            meta.put("inner_folds",request.inner());
            meta.put("inner_repeats",request.innerRepeats());
        }
        String rscript=opts.getOrDefault("rscript","Rscript");
        if (rscript.contains("/") || rscript.contains("\\")) rscript=Path.of(rscript).toAbsolutePath().toString();
        int timeout=FollowupSupport.integer(opts,"timeout",1800,1,Integer.MAX_VALUE);
        int code=process(List.of(rscript,"--vanilla","fit.R"),log,temp,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (code!=0) throw new IOException("R forest failure (exit "+code+"). "+diagnostic(log));
        try {
            for (var e:hashes.entrySet())
                if (!FollowupSupport.hash(temp.resolve(e.getKey())).equals(e.getValue()))
                    throw new IOException("Staged inputs changed during model fitting");
            ForestResults.accept(temp,dir,request,data,opts,warnings);
            if (Files.size(log)>0) warnings.add("Check R startup and package output. "+diagnostic(log));
        } catch (NoSuchFileException e) {
            throw new IOException("Missing forest worker output. Check Rscript and package installation",e);
        }
        if (pred!=null) pred.check();
        FollowupSupport.removeTree(temp);
    }
}
