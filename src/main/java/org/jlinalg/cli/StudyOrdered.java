/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.jlinalg.regression.OrdinalRegression;
import static org.jlinalg.cli.StudyRegressionDesign.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Ordered logistic ML with the MASS::polr sign convention and explicitly ordered labels. */
final class StudyOrdered {
    private StudyOrdered() {}
    private static final double Z95 = 1.959963984540054;

    static void fit(Spec spec, Matrix matrix, Map<String,String> opts, Path dir,
                    Map<String,Object> manifest) throws IOException {
        String score = FollowupSupport.required(opts,"score");
        if (!spec.terms().contains(score) || spec.factors().contains(score))
            throw new IOException("--score must name a continuous predictor in --terms");
        var levels = List.of(FollowupSupport.required(opts,"levels").split(",",-1));
        if (levels.size()<3) throw new IOException("Specify at least three ordered outcome categories in --levels");
        var order = new HashMap<String,Integer>();
        for (int i=0; i<levels.size(); i++) {
            String label = levels.get(i);
            if (label.isBlank() || !label.equals(label.strip()) || label.contains("|")
                    || label.equals("NA") || label.equals("NaN") || order.put(label,i)!=null)
                throw new IOException("Use distinct, nonmissing --levels from lowest to highest without padding or |");
        }

        int n = matrix.rows().size(), k = levels.size();
        int[] y = new int[n], counts = new int[k];
        for (int i=0; i<n; i++) {
            Observation row = matrix.rows().get(i);
            Integer category = order.get(row.outcome());
            if (category==null) throw new IOException("Outcome at row "+row.row()+" is absent from --levels");
            y[i] = category;
            counts[category]++;
        }
        for (int j=0; j<k; j++) {
            if (counts[j]==0) throw new IOException("No complete observations for level "+levels.get(j));
        }

        var model = OrdinalRegression.fit(y,matrix.x(),k,OrdinalRegression.Link.LOGIT);
        int parameters = matrix.columns().size()+k-1;
        double ll = model.logLikelihood();
        if (!Double.isFinite(ll)) throw new IOException("Invalid ordinal log likelihood. Check for separation");
        coefficients(matrix,levels,model,dir);
        try (var observed = output(dir,"observed.tsv","category","count","proportion");
             var estimates = output(dir,"estimates.tsv","row","id","observed","category","probability");
             var summary = output(dir,"fit.tsv","rows","parameters","log_likelihood","aic","iterations")) {
            for (int j=0; j<k; j++) observed.printRecord(levels.get(j),counts[j],(double)counts[j]/n);
            for (int i=0; i<n; i++) {
                var row = matrix.rows().get(i);
                double[] probabilities = model.probabilities(matrix.x()[i]);
                double sum = 0;
                for (int j=0; j<k; j++) {
                    double p = probabilities[j];
                    if (!(p>=0 && p<=1)) throw new IOException("Invalid ordinal probability at row "+row.row());
                    estimates.printRecord(row.row(),row.id(),row.outcome(),levels.get(j),p);
                    sum += p;
                }
                if (Math.abs(sum-1)>1e-10)
                    throw new IOException("Ordinal probabilities do not sum to one at row "+row.row());
            }
            summary.printRecord(n,parameters,ll,2*(parameters-ll),model.iterations());
        }
        manifest.put("model","proportional odds logit, logit P(Y <= j) = threshold[j] - X beta");
        manifest.put("score",score);
        manifest.put("levels",levels);
        manifest.put("odds_ratio","higher versus lower or equal category per unit increase, adjusted for other terms");
        manifest.put("interval","95% Wald confidence limits for odds ratios");
    }

    private static void coefficients(Matrix matrix, List<String> levels, OrdinalRegression.Result model,
                                     Path dir) throws IOException {
        double[] beta = model.coefficients(), cuts = model.thresholds(), covariance = model.covariance();
        int size = beta.length+cuts.length;
        try (var slopes = output(dir,"coefficients.tsv","term","estimate","se","z","p","odds_ratio","lower","upper");
             var thresholds = output(dir,"thresholds.tsv","threshold","estimate","se")) {
            for (int j=0; j<size; j++) {
                double se = Math.sqrt(covariance[j*size+j]);
                if (!Double.isFinite(se) || se<=0)
                    throw new IOException("Unstable ordinal standard error. Check separation and model rank");
                if (j>=beta.length) {
                    int t = j-beta.length;
                    if (!Double.isFinite(cuts[t]) || (t>0 && cuts[t]<=cuts[t-1]))
                        throw new IOException("Invalid ordinal cut points. Check category counts");
                    thresholds.printRecord(levels.get(t)+"|"+levels.get(t+1),cuts[t],se);
                    continue;
                }
                String term = matrix.columns().get(j).name();
                double b = beta[j], z = b/se;
                double lower = Math.exp(b-Z95*se), upper = Math.exp(b+Z95*se);
                if (!Double.isFinite(z) || !(lower>0) || !Double.isFinite(upper))
                    throw new IOException("Unstable odds ratio for "+term+". Check scaling and separation");
                slopes.printRecord(term,b,se,z,2*Normal.cumulative(Math.abs(z),0,1,false,false),Math.exp(b),lower,upper);
            }
        }
    }
}
