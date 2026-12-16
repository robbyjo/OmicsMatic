/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Uniform base weights, matching each supplied column's target mean. */
final class StudyBalance {
    private StudyBalance() {}

    private record State(double objective, double[] probabilities, RealVector gradient) {}

    // Minimize log mean exp((x_i - target)'theta) with the intercept profiled out.
    private static State evaluate(double[][] x, RealVector theta) {
        int p = theta.getDimension();
        double[] logits = new double[x.length], g = new double[p];
        double max = Double.NEGATIVE_INFINITY;
        for (int i=0; i<x.length; i++) {
            for (int j=0; j<p; j++) logits[i] += x[i][j]*theta.getEntry(j);
            max = Math.max(max, logits[i]);
        }
        double sum = 0;
        for (int i=0; i<x.length; i++) sum += logits[i] = Math.exp(logits[i]-max);
        for (int i=0; i<x.length; i++) {
            logits[i] /= sum;
            for (int j=0; j<p; j++) g[j] += x[i][j]*logits[i];
        }
        return new State(max + Math.log(sum/x.length), logits, new ArrayRealVector(g,false));
    }

    private static State fit(double[][] x, Map<String,Object> manifest) throws IOException {
        int p=x[0].length;
        RealVector theta = new ArrayRealVector(p);
        State s = evaluate(x,theta);
        for (int step=0; step<=100; step++) {
            var g = s.gradient;
            double[][] h = new double[p][p];
            for (int i=0; i<x.length; i++)
                for (int j=0; j<p; j++)
                    for (int k=0; k<=j; k++)
                        h[k][j] = h[j][k] += s.probabilities[i]*(x[i][j]-g.getEntry(j))*(x[i][k]-g.getEntry(k));
            var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(h,false));
            if (!(svd.getConditionNumber()<1e11) || svd.getSingularValues()[p-1]<1e-10)
                throw new IOException("Unstable balance. Remove collinear columns and check joint overlap of controls and targets");
            if (g.getLInfNorm()<=1e-10) {
                manifest.put("newton_steps",step);
                manifest.put("max_standardized_mean_error",g.getLInfNorm());
                return s;
            }
            var delta = svd.getSolver().solve(g);
            double decrement = g.dotProduct(delta);
            boolean accepted = false;
            for (double a=1; a>=1e-12; a*=0.5) {
                var next = theta.subtract(delta.mapMultiply(a));
                State t = evaluate(x,next);
                if (Double.isFinite(t.objective) && t.objective<=s.objective-1e-4*a*decrement+1e-15) {
                    theta = next;
                    s = t;
                    accepted = true;
                    break;
                }
            }
            if (!accepted) break;
        }
        throw new IOException("Balance did not converge. Check overlap or reduce the number of constraints");
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var id = FollowupSupport.required(opts,"id");
        var group = FollowupSupport.required(opts,"target");
        String[] names = FollowupSupport.required(opts,"values").split(",",-1);
        int p = names.length;
        var all = new ArrayList<>(List.of(id,group));
        all.addAll(List.of(names));
        if (all.stream().anyMatch(String::isBlank) || new HashSet<>(all).size()!=p+2)
            throw new IOException("Specify distinct ID, target and covariate columns");
        var ids = new LinkedHashMap<String,Integer>();
        var controls = new ArrayList<double[]>();
        int nt=0;
        double[] target=new double[p], mean=new double[p], sd=new double[p];
        try (var input=open(path,all.toArray(String[]::new))) {
            for (var r : input) {
                String key=field(r,id);
                double status=number(field(r,group),group);
                if (status!=0 && status!=1) throw new IOException("Use target 1 for reference rows and 0 for controls");
                if (ids.put(key,(int)status)!=null) throw new IOException("Use unique IDs for all rows");
                double[] values=new double[p];
                for (int j=0;j<p;j++) values[j]=number(field(r,names[j]),names[j]);
                if (status==1) {
                    nt++;
                    for (int j=0;j<p;j++) target[j]+=(values[j]-target[j])/nt;
                } else {
                    controls.add(values);
                    for (int j=0;j<p;j++) mean[j]+=(values[j]-mean[j])/controls.size();
                }
            }
        }
        if (nt==0 || controls.size()<=p)
            throw new IOException("Supply both groups with more controls than balancing columns");
        double[][] x=controls.toArray(double[][]::new);
        for (int j=0;j<p;j++) {
            double min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY;
            for (double[] row : x) {
                min=Math.min(min,row[j]);
                max=Math.max(max,row[j]);
                sd[j]=Math.hypot(sd[j],row[j]-mean[j]);
            }
            sd[j]/=Math.sqrt(x.length);
            if (!(target[j]>min && target[j]<max && Double.isFinite(sd[j]) && sd[j]>0))
                throw new IOException("Target mean must be inside the control range for "+names[j]+". Check coding and overlap");
            for (double[] row : x) row[j]=(row[j]-target[j])/sd[j];
        }
        State best=fit(x,manifest);
        double squares=0;
        for (double prob : best.probabilities) {
            if (!(prob>0)) throw new IOException("Numerical zero weight. Check overlap and constraints");
            squares+=prob*prob;
        }
        manifest.put("control_ess",1/squares);
        manifest.put("targets",nt);
        manifest.put("controls",x.length);
        if (1/squares<x.length/2.0)
            warnings.add("Effective control sample size is below half the original count. Inspect extreme weights and overlap.");
        try (var out = VariantScoreAnalysis.output(dir,"results.tsv","id","target","weight");
             var diagnostics = VariantScoreAnalysis.output(dir,"balance.tsv","covariate","target_mean","control_mean","weighted_mean")) {
            int i=0;
            for (var e : ids.entrySet())
                out.printRecord(e.getKey(),e.getValue(),e.getValue()==1 ? 1.0 : nt*best.probabilities[i++]);
            for (int j=0;j<p;j++)
                diagnostics.printRecord(names[j],target[j],mean[j],target[j]+sd[j]*best.gradient.getEntry(j));
        }
    }
}
