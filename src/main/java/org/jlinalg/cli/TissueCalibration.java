/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

final class TissueCalibration {
    private TissueCalibration() {}

    static double[][] variability(double[][] g, TissueGraph.Graph graph, String weight,
                                  boolean historical, boolean normalizeMean, boolean addOne,
                                  double[][] cosineSpace) throws IOException {
        if (!Set.of("exp_cos","uniform","spatial_connectivities").contains(weight))
            throw new IOException("Unknown neighborhood weight " + weight);
        if (!historical && (normalizeMean || weight.equals("uniform")))
            throw new IOException("Mean normalization and uniform weights are P009 options. Use --release p009");
        double[][] normalized=weight.equals("exp_cos") ? unitRows(cosineSpace) : null;
        double[][] result=new double[g.length][g[0].length];
        for (int i=0;i<g.length;i++) {
            var edges=graph.rows().get(i);
            double[] weights=new double[edges.size()];
            double self=1;
            for (int k=0;k<edges.size();k++) {
                var edge=edges.get(k);
                if (edge.to()==i) self=edge.weight();
                weights[k]=switch(weight) {
                    case "exp_cos" -> Math.exp(dot(normalized[i],normalized[edge.to()]));
                    case "spatial_connectivities" -> edge.weight();
                    default -> 1;
                };
            }
            boolean multiply=historical && !weight.equals("spatial_connectivities");
            for (int j=0;j<g[i].length;j++) {
                double center=g[i][j]*(multiply?self:1), squares=0, sum=0, weightSum=0;
                int count=0;
                for (int k=0;k<edges.size();k++) {
                    var edge=edges.get(k);
                    double value=g[edge.to()][j]*(multiply?edge.weight():1);
                    if (!Double.isFinite(value)) continue;
                    double diff=value-center;
                    squares+=weights[k]*diff*diff; weightSum+=weights[k]; sum+=value; count++;
                }
                if (weightSum==0) throw new IOException("No finite weighted expression in a graph neighborhood. Check missing predictions");
                double spread=Math.sqrt(squares/weightSum);
                if (normalizeMean && spread>0) spread/=sum/count;
                result[i][j]=addOne ? spread+1 : spread;
            }
        }
        return result;
    }

    private static double[][] unitRows(double[][] data) throws IOException {
        double[][] output=new double[data.length][];
        for (int r=0;r<data.length;r++) {
            double len=Math.sqrt(dot(data[r],data[r]));
            if (!Double.isFinite(len)) throw new IOException("Cosine weighting requires finite prediction features");
            output[r]=data[r].clone();
            if (len>=10*Math.ulp(1.0)) for (int j=0;j<output[r].length;j++) output[r][j]/=len;
        }
        return output;
    }

    private static double dot(double[] a,double[] b) {
        double total=0;
        for (int i=0;i<a.length;i++) total+=a[i]*b[i];
        return total;
    }

    static final class Scores {
        private double[] data=new double[16];
        private int count;
        void add(double value) {
            if (count==data.length) data=Arrays.copyOf(data,2*count);
            data[count++]=value;
        }
        void sort() {data=Arrays.copyOf(data,count); Arrays.sort(data);}
        double quantile(double alpha) {return TissueTables.quantile(data,Math.ceil((count+1.0)*(1-alpha))/count);}
    }
    private record Pool(Scores lo,Scores hi) {
        Pool(){this(new Scores(),new Scores());}
        void add(double residual,double score,boolean symmetric) {
            if (!Double.isFinite(score) || residual==0) return;
            if (symmetric || residual<0) lo.add(score);
            else if (residual>0) hi.add(score);
        }
        void sort(){lo.sort();hi.sort();}
        boolean small(boolean symmetric){return lo.count<100 || !symmetric && hi.count<100;}
    }
    record Threshold(double group, int lowCount, int highCount, boolean pooled, double low, double high) {}
    record Intervals(double[][] scores,double[][] residuals,double[][] lower,double[][] upper,
                     Map<Double,Threshold> thresholds,long missingGroups,long nonfiniteBounds) {}

    static Intervals intervals(double[][] predictions,double[][] observed,int[] calib,double[][] scale,
                               double[][] groups,double alpha,boolean symmetric) {
        int n=predictions.length, p=predictions[0].length;
        var strata=new TreeMap<Double,Pool>();
        for (double[] row:groups) for (double label:row)
            if (Double.isFinite(label)) strata.computeIfAbsent(label==0?0.0:label,k->new Pool());
        var global=new Pool();
        double[][] score=new double[n][calib.length], error=new double[n][calib.length];
        for (int i=0;i<n;i++) for (int j=0;j<calib.length;j++) {
            int col=calib[j];
            double residual=observed[i][j]-predictions[i][col], s=Math.abs(residual)/scale[i][col];
            error[i][j]=residual; score[i][j]=s;
            global.add(residual,s,symmetric);
            double label=groups[i][col];
            if (Double.isFinite(label)) strata.get(label==0?0.0:label).add(residual,s,symmetric);
        }
        global.sort();
        var thresholds=new TreeMap<Double,Threshold>();
        for (var entry:strata.entrySet()) {
            var local=entry.getValue(); local.sort();
            boolean pooled=local.small(symmetric);
            var used=pooled?global:local;
            double lo=used.lo.quantile(alpha),hi=symmetric?lo:used.hi.quantile(alpha);
            if (!symmetric && (!Double.isFinite(lo) || !Double.isFinite(hi))) {lo=Double.NaN;hi=Double.NaN;}
            thresholds.put(entry.getKey(),new Threshold(entry.getKey(),used.lo.count,symmetric?used.lo.count:used.hi.count,pooled,lo,hi));
        }
        double[][] low=new double[n][p], high=new double[n][p];
        long missing=0, nonfinite=0;
        for (int i=0;i<n;i++) for (int j=0;j<p;j++) {
            double label=groups[i][j];
            if (!Double.isFinite(label)) {missing++;continue;} // Upstream initializes and leaves both endpoints at zero.
            var cutoff=thresholds.get(label==0?0.0:label);
            low[i][j]=predictions[i][j]-scale[i][j]*cutoff.low;
            high[i][j]=predictions[i][j]+scale[i][j]*cutoff.high;
            if (!Double.isFinite(low[i][j]) || !Double.isFinite(high[i][j])) nonfinite++;
        }
        return new Intervals(score,error,low,high,thresholds,missing,nonfinite);
    }
}
