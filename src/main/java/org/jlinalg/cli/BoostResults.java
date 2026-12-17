/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.BoostModelCli.*;
import static org.jlinalg.cli.AnalysisFileSupport.number;

/** Consume worker rows in plan order. Keep validation, refits and training scores separate. */
final class BoostResults {
    private BoostResults() {}

    static double[] vector(BufferedReader in,int run,String id,int n,boolean probability) throws IOException {
        String line=in.readLine();
        if (line==null) throw new IOException("Missing classifier row");
        String[] fields=line.split("\t",-1);
        int start=probability?2:3;
        if (fields.length!=start+n || !fields[0].equals(Integer.toString(run))
                || !(probability?fields[1]:fields[1]+"/"+fields[2]).equals(id))
            throw new IOException("Unexpected classifier dimensions, order or model settings");
        double[] values=new double[n];
        double total=0;
        for (int i=0;i<n;i++) {
            double v=number(fields[start+i],"classifier output");
            if (v<0 || v>1) throw new IOException("Classifier value outside [0,1]");
            values[i]=v;
            total+=v;
        }
        // Float32 softmax rows have small rounding errors. Zero gain is valid for an unsplit model.
        if (Math.abs(total-1)>1e-5 && (probability || total!=0))
            throw new IOException("Invalid probability or normalized gain total");
        if (probability) for (int i=0;i<n;i++) values[i]/=total;
        return values;
    }

    private static void probabilities(TableWriter writer,String run,String id,String observed,
                                      double[] probs,List<String> labels) throws IOException {
        int best=0;
        for (int k=1;k<probs.length;k++) if (probs[k]>probs[best]) best=k;
        for (int k=0;k<probs.length;k++)
            writer.printRecord(run,id,observed,labels.get(best),"C"+(k+1),probs[k]);
    }

    private static void metrics(TableWriter writer,String scope,int repeat,int fold,int member,
                                Map<String,Double> scores) throws IOException {
        for (var e:scores.entrySet()) writer.printRecord(scope,repeat,fold,member,e.getKey(),e.getValue());
    }

    private static void summarize(TableWriter writer,
            Map<Integer,Map<Integer,List<Map<String,Double>>>> groups) throws IOException {
        var repeats=new ArrayList<Map<String,Double>>();
        for (var repeat:groups.entrySet()) {
            var folds=new ArrayList<Map<String,Double>>();
            for (var fold:repeat.getValue().entrySet()) {
                var mean=BoostScores.mean(fold.getValue());
                metrics(writer,"fold_mean",repeat.getKey(),fold.getKey(),0,mean);
                folds.add(mean);
            }
            var mean=BoostScores.mean(folds);
            metrics(writer,"repeat_mean",repeat.getKey(),0,0,mean);
            repeats.add(mean);
        }
        metrics(writer,"median",0,0,0,BoostScores.median(repeats));
    }

    static void tuning(Path dir,Map<Integer,Double> auc) throws IOException {
        double best=Collections.max(auc.values());
        int selected=auc.entrySet().stream().filter(e->e.getValue()==best)
                .mapToInt(Map.Entry::getKey).min().orElseThrow();
        try (var out=output(dir,"tuning.tsv","trees","training_roc_auc","selected")) {
            for (var e:auc.entrySet()) out.printRecord(e.getKey(),e.getValue(),e.getKey()==selected);
        }
    }

    static void accept(Path temp,Path dir,Request req,ForestTable.Data data,List<String> labels,
                       int[] y,List<String> warnings) throws IOException {
        String versions=Files.readString(temp.resolve("versions.txt"));
        if (!versions.matches("[0-9][a-zA-Z0-9.+_-]*(\t[0-9][a-zA-Z0-9.+_-]*){4}"))
            throw new IOException("Invalid classifier runtime versions");
        Files.writeString(dir.resolve("versions.tsv"),"python\txgboost\tsklearn\tnumpy\tscipy\n"+versions+"\n");
        if (!versions.startsWith(req.mode().equals("fit")?"3.10.13\t1.7.4\t1.5.2\t1.26.4\t1.11.4"
                :"3.10.13\t1.7.3\t1.3.0\t1.22.4\t1.11.4"))
            warnings.add("Runtime differs from the tested configuration. Compare versions.tsv with the documented requirements before interpreting results.");
        int k=labels.size(),p=data.features().size(),external=data.external().size();
        try (var key=output(dir,"labels.tsv","class","response")) {
            for (int i=0;i<k;i++) key.printRecord("C"+(i+1),labels.get(i));
        }
        boolean tune=req.mode().equals("tune"),balanced=req.mode().equals("balanced");
        var grouped=new LinkedHashMap<Integer,Map<Integer,List<Map<String,Double>>>>();
        var training=new LinkedHashMap<Integer,Double>();
        double[][] sums=new double[external][k];
        double[] gains=new double[p];
        int models=0,refits=0,flat=0,run=0;
        try (var in=Files.newBufferedReader(temp.resolve("scores.txt"));
             var splits=output(dir,"split.tsv","run","role","id");
             var summary=output(dir,"models.tsv","run","repeat","fold","member","trees","training","test","purpose");
             var importance=output(dir,"gain.tsv","run","feature","gain");
             var predictions=tune?null:output(dir,"probabilities.tsv","run","id","observed","predicted","class","probability");
             var report=tune?null:output(dir,"report.tsv","run","class","precision","recall","f1","support");
             var scores=tune?null:output(dir,"metrics.tsv","scope","repeat","fold","member","metric","value")) {
            for (Job job:req.jobs()) {
                run++;
                int[] test=job.test(),train=job.train();
                String purpose=tune?"training_grid":test.length==0?"external_refit":"validation";
                summary.printRecord(run,job.repeat(),job.fold(),job.member(),job.trees(),train.length,
                        tune?0:test.length,purpose);
                for (int i:train) splits.printRecord(run,"train",data.ids().get(i));
                var gain=vector(in,run,train.length+"/"+job.trees(),p,false);
                if (Arrays.stream(gain).sum()==0) flat++;
                for (int i=0;i<p;i++) {
                    importance.printRecord(run,data.features().get(i),gain[i]);
                    if (test.length>0 && !tune) gains[i]+=gain[i];
                }
                if (test.length>0) {
                    int[] observed=new int[test.length];
                    double[][] probs=new double[test.length][];
                    for (int j=0;j<test.length;j++) {
                        int i=test[j];
                        observed[j]=y[i];
                        probs[j]=vector(in,run,"R"+(i+1),k,true);
                        if (!tune) {
                            String id=data.ids().get(i);
                            splits.printRecord(run,"test",id);
                            probabilities(predictions,Integer.toString(run),id,labels.get(y[i]),probs[j],labels);
                        }
                    }
                    var evaluated=BoostScores.evaluate(observed,probs,k==2?1:-1);
                    if (tune) training.put(job.trees(),evaluated.metrics().get("roc_auc"));
                    else {
                        models++;
                        for (var l:evaluated.lines())
                            report.printRecord(run,l.label(),l.precision(),l.recall(),l.f1(),l.support());
                        metrics(scores,"member",job.repeat(),job.fold(),job.member(),evaluated.metrics());
                        grouped.computeIfAbsent(job.repeat(),a->new LinkedHashMap<>())
                                .computeIfAbsent(job.fold(),b->new ArrayList<>()).add(evaluated.metrics());
                    }
                }
                if (job.external()) {
                    refits++;
                    for (int i=0;i<external;i++) {
                        double[] values=vector(in,run,"E"+(i+1),k,true);
                        probabilities(predictions,Integer.toString(run),data.external().get(i),"",values,labels);
                        for (int j=0;j<k;j++) sums[i][j]+=values[j];
                    }
                }
            }
            if (in.readLine()!=null) throw new IOException("Extra classifier rows");
            if (balanced) {
                summarize(scores,grouped);
                for (int j=0;j<p;j++) importance.printRecord("validation_mean",data.features().get(j),gains[j]/models);
                for (int i=0;i<external;i++) {
                    for (int j=0;j<k;j++) sums[i][j]/=refits;
                    probabilities(predictions,"refit_mean",data.external().get(i),"",sums[i],labels);
                }
            }
        }
        if (flat>0) warnings.add("Zero gain in "+flat+" model(s). Check training sizes and predictor variation.");
        if (tune) tuning(dir,training);
    }
}
