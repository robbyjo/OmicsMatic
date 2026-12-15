/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import jdistlib.T;
import org.apache.commons.math3.special.Gamma;
import static org.jlinalg.cli.AnalysisFileSupport.number;
import static org.jlinalg.cli.StudyStatsTable.emit;

final class StudyStatsTests {
    private StudyStatsTests() {}

    static void calculate(String op, StudyStatsTable t, Path dir, List<String> warnings) throws IOException {
        switch (op) {
            case "ranknorm" -> ranknorm(t,dir);
            case "sumz" -> sumz(t,dir,warnings);
            case "ptdt", "ptdt-summary" -> transmission(t,dir,op.equals("ptdt-summary"));
            case "auc-se" -> {
                try (var w = t.writer(dir,"results.tsv","row","auc","positive","negative","se")) {
                    for (int i=0;i<t.rows();i++) {
                        double a=t.column(0)[i];
                        int p=count(t.column(1)[i],1), n=count(t.column(2)[i],1);
                        w.printRecord(i+1,a,p,n,seAuc(a,p,n));
                    }
                }
            }
            case "fisher" -> fisher(t,dir,warnings);
            default -> throw new IOException("Unknown operation " + op);
        }
    }

    static int count(double v,int min) throws IOException {
        if (v<min || v!=Math.rint(v) || v>Integer.MAX_VALUE)
            throw new IOException("Expected an integer count of at least "+min+", got "+v);
        return (int)v;
    }

    static double seAuc(double a, int p, int n) throws IOException {
        if (!(a>=0 && a<=1) || p<1 || n<1) throw new IOException("AUC must be in [0,1] with both classes present");
        double d1=(p-1)*(a/(2-a)-a*a);
        double d2=(n-1)*(2*a*a/(1+a)-a*a);
        return Math.sqrt((a*(1-a)+d1+d2)/((double)p*n));
    }

    static double[] ranks(double[] data, String method) throws IOException {
        Integer[] order=new Integer[data.length];
        for (int i=0;i<order.length;i++) order[i]=i;
        Arrays.sort(order,Comparator.comparingDouble(i -> data[i]));
        double[] r=new double[data.length];
        for (int i=0,end;i<order.length;i=end) {
            end=i+1;
            while (end<order.length && data[order[end]]==data[order[i]]) end++;
            for (int j=i;j<end;j++) r[order[j]]=switch(method) {
                case "first" -> j+1;
                case "last" -> end-(j-i);
                case "min" -> i+1;
                case "max" -> end;
                case "average" -> (i+1.0+end)/2;
                default -> throw new IOException("Choose average, first, last, min or max for --ties");
            };
        }
        return r;
    }

    private static void ranknorm(StudyStatsTable t, Path dir) throws IOException {
        double k=number(t.options().getOrDefault("offset","0.375"),"offset");
        if (k<0 || k>0.5) throw new IOException("Use an offset between 0 and 0.5");
        try (var w=t.writer(dir,"results.tsv","row","column","n","rank","z")) {
            for (var group : t.groups().entrySet()) {
                int[] indices=group.getValue();
                for (int c=0;c<t.names().size();c++) {
                    double[] ranks=ranks(t.slice(c,indices),t.options().getOrDefault("ties","average"));
                    for (int i=0;i<indices.length;i++) {
                        double prob=(ranks[i]-k)/(indices.length+1.0-2*k);
                        emit(w,group.getKey(),indices[i]+1,t.names().get(c),indices.length,ranks[i],
                                Normal.quantile(prob,0,1,true,false));
                    }
                }
            }
        }
    }

    private static void sumz(StudyStatsTable t, Path dir, List<String> warnings) throws IOException {
        boolean log=switch (t.options().getOrDefault("log-input","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use true or false for --log-input");
        };
        try (var w=t.writer(dir,"results.tsv","total","used","z","p","log_p");
             var rows=t.writer(dir,"contributions.tsv","row","weight","z","included")) {
            for (var g : t.groups().entrySet()) {
                int n=0;
                double norm=0;
                var sum=new DoubleSummaryStatistics();
                for (int i : g.getValue()) {
                    double p=t.column(0)[i];
                    double weight=t.names().size()==1 ? 1 : t.column(1)[i];
                    if (t.options().containsKey("sample-size")) weight=Math.sqrt(count(weight,1));
                    if (log ? p>=0 : p<=0 || p>=1) {
                        emit(rows,g.getKey(),i+1,weight,"NA",false);
                        continue;
                    }
                    double z=Normal.quantile(p,0,1,false,log);
                    sum.accept(z*weight);
                    norm=Math.hypot(norm,weight);
                    emit(rows,g.getKey(),i+1,weight,z,true);
                    n++;
                }
                int total=g.getValue().length;
                if (n<total) warnings.add("Stratum "+g.getKey()+" omitted "+(total-n)
                        +" invalid probabilities and their weights. Check contributions.tsv.");
                if (n<2 || norm==0) {
                    warnings.add("No combination for "+g.getKey()+". Supply at least two valid probabilities and nonzero weight norm.");
                    emit(w,g.getKey(),total,n,"NA","NA","NA");
                } else {
                    double z=sum.getSum()/norm;
                    if (!Double.isFinite(z) || !Double.isFinite(norm)) throw new IOException("Rescale weights or check tail probabilities");
                    emit(w,g.getKey(),total,n,z,Normal.cumulative(z,0,1,false,false),Normal.cumulative(z,0,1,false,true));
                }
            }
        }
    }

    private static double sd(double[] values) {
        double mean=Arrays.stream(values).average().orElseThrow();
        return Math.sqrt(Arrays.stream(values).map(x -> (x-mean)*(x-mean)).sum()/(values.length-1));
    }

    private static void transmission(StudyStatsTable t, Path dir, boolean summary) throws IOException {
        try (var w=t.writer(dir,"results.tsv","row","n","sd_midparent","mean","se","t","df","p","lower95","upper95")) {
            if (summary) {
                for (int i=0;i<t.rows();i++) {
                    test(w,List.of(),i+1,count(t.column(2)[i],2),"NA",t.column(0)[i],t.column(1)[i]);
                }
                return;
            }
            try (var d=t.writer(dir,"deviations.tsv","row","midparent","deviation")) {
                int index=0;
                for (var g : t.groups().entrySet()) {
                    int[] rows=g.getValue();
                    int n=rows.length;
                    if (n<2) throw new IOException("Need multiple trios for "+g.getKey());
                    double[] means=new double[n], deviations=new double[n];
                    for (int i=0;i<n;i++)
                        means[i]=t.column(1)[rows[i]]*0.5+t.column(2)[rows[i]]*0.5;
                    double scale=sd(means);
                    if (!(scale>0 && Double.isFinite(scale)))
                        throw new IOException("Undefined midparent SD for "+g.getKey()+". Check parent scores");
                    for (int i=0;i<n;i++) {
                        deviations[i]=(t.column(0)[rows[i]]-means[i])/scale;
                        emit(d,g.getKey(),rows[i]+1,means[i],deviations[i]);
                    }
                    test(w,g.getKey(),++index,n,scale,Arrays.stream(deviations).average().orElseThrow(),
                            sd(deviations)/Math.sqrt(n));
                }
            }
        }
    }

    private static void test(VariantScoreAnalysis.TableWriter w, List<String> key, int index, int n,
                             Object sd, double mean, double se) throws IOException {
        if (!(se>0 && Double.isFinite(se) && Double.isFinite(mean)))
            throw new IOException("Invalid mean or standard error. Check row or group "+index+" for constant deviations");
        double stat=mean/se;
        double critical=T.quantile(.975,n-1,true,false);
        emit(w,key,index,n,sd,mean,se,stat,n-1,2*T.cumulative(-Math.abs(stat),n-1,true,false),
                mean-critical*se,mean+critical*se);
    }

    private static double logChoose(int n,int k) {
        return Gamma.logGamma(n+1.0)-Gamma.logGamma(k+1.0)-Gamma.logGamma(n-k+1.0);
    }

    // Normalize conditional hypergeometric weights relative to the mode to avoid underflow near the center.
    static double exact(int a,int b,int c,int d) throws IOException {
        if ((long)a+b+c+d>Integer.MAX_VALUE) throw new IOException("Contingency table total exceeds the supported range");
        int first=a+b, second=c+d, positive=a+c;
        int lo=Math.max(0,positive-second), hi=Math.min(positive,first);
        if (lo==hi) return 1;
        int mode=(int)Math.floor((first+1.0)*(positive+1.0)/(first+second+2.0));
        double center=logChoose(first,mode)+logChoose(second,positive-mode);
        double limit=logChoose(first,a)+logChoose(second,c)+Math.log1p(1e-7);
        var tail=new DoubleSummaryStatistics();
        var all=new DoubleSummaryStatistics();
        for (int x=lo;x<=hi;x++) {
            double log=logChoose(first,x)+logChoose(second,positive-x);
            double p=Math.exp(log-center);
            all.accept(p);
            if (log<=limit) tail.accept(p);
        }
        return tail.getSum()/all.getSum();
    }

    private static void fisher(StudyStatsTable t, Path dir, List<String> warnings) throws IOException {
        int fixed=0;
        try (var w=t.writer(dir,"results.tsv","row","a","b","c","d","p")) {
            for (int i=0;i<t.rows();i++) {
                int a=count(t.column(0)[i],0), b=count(t.column(1)[i],0);
                int c=count(t.column(2)[i],0), d=count(t.column(3)[i],0);
                double p=exact(a,b,c,d);
                if (a+b==0 || c+d==0 || a+c==0 || b+d==0) fixed++;
                w.printRecord(i+1,a,b,c,d,p);
            }
        }
        if (fixed>0) warnings.add(fixed+" tables have an empty margin. No variation is possible with those margins.");
    }
}
