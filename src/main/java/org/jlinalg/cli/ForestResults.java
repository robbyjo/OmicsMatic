/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import org.jlinalg.cli.ForestModelCli.Request;
import org.jlinalg.cli.ForestTable.Data;

/** Check the independent plan against every worker row before publishing. */
final class ForestResults {
    private ForestResults() {}
    private static void require(boolean b,String message) throws IOException {
        if (!b) throw new IOException("Forest output check failed. "+message);
    }
    private static CSVRecord row(Iterator<CSVRecord> it,int run) throws IOException {
        require(it.hasNext(),"Incomplete table for run "+run);
        CSVRecord r=it.next();
        require(Integer.toString(run).equals(field(r,"run")),"Incorrect run or row order");
        return r;
    }
    static void accept(Path src,Path dir,Request req,Data d,Map<String,String> opts,
                       List<String> warnings) throws IOException {
        var done=JsonParser.parseString(Files.readString(src.resolve("done.json"))).getAsJsonObject();
        require(done.get("runs").getAsInt()==req.plan().size(),"Wrong number of models");
        var notes=done.get("notes");
        if (notes.isJsonArray()) for (var v:notes.getAsJsonArray()) warnings.add("R reported "+v.getAsString());
        else warnings.add("R reported "+notes.getAsString());
        var expected=new HashSet<>(List.of("R","randomForest","jsonlite"));
        if (req.engine().equals("caret")) expected.add("caret");
        try (var versions=open(src.resolve("versions.tsv"),"package","version")) {
            for (var r:versions) {
                require(expected.remove(field(r,"package")),"Unexpected or duplicate package");
                field(r,"version");
            }
        }
        require(expected.isEmpty(),"Missing software versions");
        Files.copy(src.resolve("versions.tsv"),dir.resolve("versions.tsv"));
        models(src,dir,req,d);
        predictions(src,dir,req,d,opts,warnings);
    }
    static void models(Path src,Path dir,Request req,Data d) throws IOException {
        boolean tune=req.mtry().size()>1;
        try (var models=open(src.resolve("models.tsv"),"run","training","trees","mtry","per_class");
             var imp=open(src.resolve("importance.tsv"),"run","feature","value");
             var tuning=tune?open(src.resolve("tuning.tsv"),"run","mtry","score"):null;
             var report=output(dir,"models.tsv","run","seed","training","trees","mtry","per_class");
             var importance=output(dir,"importance.tsv","run","feature","decrease");
             var scores=tune?output(dir,"tuning.tsv","run","mtry","metric","score"):null) {
            var mi=models.iterator();
            var pi=imp.iterator();
            var ti=tune?tuning.iterator():null;
            for (var split:req.plan()) {
                int run=split.run();
                var r=row(mi,run);
                int train=req.rows()-split.test().size();
                require(positive(field(r,"training"),"training")==train,"Incorrect training count");
                require(positive(field(r,"trees"),"trees")==req.trees(),"Wrong tree count");
                int best=positive(field(r,"mtry"),"mtry");
                require(req.mtry().contains(best),"Chosen mtry outside grid");
                int perClass=0;
                if (req.balanced()) {
                    var excluded=new HashSet<>(split.test());
                    int[] counts=new int[req.classes()];
                    for (int i=0;i<req.rows();i++)
                        if (!excluded.contains(i+1)) counts[d.levels().indexOf(d.responses().get(i))]++;
                    perClass=Arrays.stream(counts).min().orElseThrow();
                }
                require(Integer.toString(perClass).equals(field(r,"per_class")),"Unexpected class sample size");
                report.printRecord(run,split.seed(),train,req.trees(),best,perClass);
                if (tune) {
                    double optimum=Double.NEGATIVE_INFINITY,selected=Double.NaN;
                    for (int m:req.mtry()) {
                        var t=row(ti,run);
                        require(positive(field(t,"mtry"),"mtry")==m,"Tuning grid changed");
                        double x=number(field(t,"score"),"tuning score");
                        require(x>=0 && (req.classes()==0 || x<=1),"Invalid tuning score");
                        scores.printRecord(run,m,req.classes()==0?"RMSE":"Accuracy",x);
                        double goal=req.classes()==0?-x:x;
                        optimum=Math.max(optimum,goal);
                        if (m==best) selected=goal;
                    }
                    require(Math.abs(optimum-selected)<=1e-12*Math.max(1,Math.abs(optimum)),"Suboptimal mtry");
                }
                for (int j:split.predictors()) {
                    var a=row(pi,run);
                    require(field(a,"feature").equals("X"+j),"Wrong feature order");
                    importance.printRecord(run,d.features().get(j-1),number(field(a,"value"),"importance"));
                }
            }
            require(!mi.hasNext()&&!pi.hasNext()&&(!tune||!ti.hasNext()),"Extra model or feature rows");
        }
    }
    // Compare integers to a decimal vote boundary, including a cutoff just below one.
    static BigDecimal voteCutoff(String text,int trees) throws IOException {
        try {
            BigDecimal p=new BigDecimal(text);
            if (p.signum()>=0 && p.compareTo(BigDecimal.ONE)<=0)
                return p.multiply(BigDecimal.valueOf(trees));
        } catch (NumberFormatException ignored) {}
        throw new IOException("Choose a decimal --threshold in [0,1]");
    }

    static boolean above(double fraction,int trees,BigDecimal cutoff) {
        return BigDecimal.valueOf(Math.round(fraction*trees)).compareTo(cutoff)>0;
    }

    static void predictions(Path src,Path dir,Request req,Data d,Map<String,String> opts,
                            List<String> warnings) throws IOException {
        int k=req.classes();
        int positive=opts.containsKey("positive")?d.levels().indexOf(opts.get("positive")):-1;
        boolean threshold=opts.containsKey("threshold");
        BigDecimal cut=threshold?voteCutoff(opts.get("threshold"),req.trees()):null;
        int ties=0,undefined=0;
        try (var predictions=open(src.resolve("predictions.tsv"),"run","id");
             var result=output(dir,"predictions.tsv","run","id","observed","prediction","above_threshold");
             var probs=k>0?output(dir,"probabilities.tsv","run","id","class","probability"):null;
             var metrics=req.plan().size()>1?output(dir,"metrics.tsv","run","test_size","metric","value"):null) {
            var header=new ArrayList<>(List.of("run","id"));
            if (k==0) header.add("estimate");
            else for (int j=1;j<=k;j++) header.add("C"+j);
            require(header.equals(predictions.getHeaderNames()),"Wrong response or class order");
            var it=predictions.iterator();
            for (var split:req.plan()) {
                int run=split.run();
                boolean external=run==0;
                int n=external?d.external().size():split.test().size();
                int[] obs=new int[n],pred=new int[n];
                double[] y=new double[n],fitted=new double[n];
                double[][] probability=new double[n][k];
                for (int i=0;i<n;i++) {
                    var r=row(it,run);
                    int j=external?i:split.test().get(i)-1;
                    require(field(r,"id").equals((external?"E":"R")+(j+1)),"Prediction identity or order changed");
                    String id=external?d.external().get(j):d.ids().get(j);
                    String actual=external?"":d.responses().get(j);
                    if (k==0) {
                        if (!external) y[i]=number(actual,"observed response");
                        fitted[i]=number(field(r,"estimate"),"prediction");
                        result.printRecord(run,id,actual,fitted[i],"");
                    } else {
                        double max=-1,sum=0;
                        int maxima=0;
                        for (int c=0;c<k;c++) {
                            double p=number(field(r,"C"+(c+1)),"probability");
                            require(p>=0 && p<=1 && Math.abs(p*req.trees()-Math.rint(p*req.trees()))<1e-5,
                                    "Invalid vote fraction");
                            probability[i][c]=p;
                            sum+=p;
                            if (p>max) { max=p; pred[i]=c; maxima=1; }
                            else if (p==max) maxima++;
                            probs.printRecord(run,id,d.levels().get(c),p);
                        }
                        require(Math.abs(sum-1)<1e-9,"Class probabilities do not sum to one");
                        if (maxima>1) ties++;
                        if (!external) obs[i]=d.levels().indexOf(actual);
                        result.printRecord(run,id,actual,d.levels().get(pred[i]),
                                threshold?Boolean.toString(above(probability[i][positive],req.trees(),cut)):"");
                    }
                }
                if (!external) {
                    var scores=k==0?ForestMetrics.regression(y,fitted):
                            ForestMetrics.classification(obs,pred,probability,positive);
                    if (scores.size()<(k==0?3:positive<0?2:6)) undefined++;
                    for (var s:new TreeMap<>(scores).entrySet())
                        metrics.printRecord(run,n,s.getKey(),s.getValue());
                }
            }
            require(!it.hasNext(),"Extra prediction rows");
        }
        if (ties>0) warnings.add("Equal top votes in "+ties+" rows. The first tied class in training order was chosen.");
        if (undefined>0) warnings.add("Undefined scores omitted in "+undefined+
                " runs. Check class counts, variation and test size.");
    }
}
