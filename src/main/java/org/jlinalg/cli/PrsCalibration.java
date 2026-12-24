/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PgsCalibration;
import org.jlinalg.genetics.PgsDeciles;
import static org.jlinalg.cli.PrsCalibrationInput.TRAITS;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P191 calibration of six raw scores using the supplied ancestry PCs. */
final class PrsCalibration {
    private PrsCalibration() {}
    static final String HELP="""
            prs-validation calibrate --input ROSTER.tsv [--score-dir CSV_DIR] --out NEW
              P191. Use person_id, sex_at_birth, PC1..PC15 and six <trait>_pgs_uncalibrated columns.
              Alternatively supply six AoUPRS <trait>_scores.csv files with s and sum_weights.
              Traits are asthma, ckd, coronary_heart_disease, hypercholesterolemia, breast_cancer,
              prostate_cancer. Add all six binary trait columns for prevalence by score decile.
              Check the complete-case roster and sex-specific masks. Fit mean and log variance on PC1..PC10.
              Keep the results private. See docs/literature/prs-calibration.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out","score-dir"));
        return VariantScoreAnalysis.execute("prs-validation","calibrate",opts,out,err,
                (dir,log,warnings) -> analyze(opts,dir,log,warnings));
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> log,List<String> warnings)
            throws IOException {
        var cohort=PrsCalibrationInput.read(opts,dir,log,warnings);
        var rows=cohort.kept;
        int n=rows.size();
        var pcs=new double[n][];
        for (int i=0;i<n;i++) pcs[i]=rows.get(i).pcs();
        double[][] results=new double[TRAITS.size()][n];
        var headers=new ArrayList<String>();
        headers.add("person_id");
        log.put("method","P191, Gaussian mean and log variance with an intercept and PC1 through PC10");
        log.put("optimizer","BFGS with analytical gradients, R default tolerance and 100 gradient evaluations");
        warnings.add("Use the supplied ancestry PCs and check upstream relatedness filtering. Calibration fits the complete cohort before any split. "
                +"These within-cohort results are not held-out estimates or individual disease probabilities. Keep participant files private.");
        int unconverged=0;
        try (var models=output(dir,"models.tsv","trait","used","masked","rank","loss","fn_count","gr_count","convergence","status");
             var coefficients=output(dir,"coefficients.tsv","trait","term","mean","log_variance");
             var bins=cohort.phenotypes ? output(dir,"deciles.tsv","trait","decile","mean_prs","cases","total",
                     "prevalence","se","lower_ci","upper_ci") : null) {
            for (int j=0;j<TRAITS.size();j++) {
                String name=TRAITS.get(j);
                headers.add(name+"_pgs");
                double[] raw=new double[n];
                int[] outcome=new int[n];
                for (int i=0;i<n;i++) {
                    var row=rows.get(i);
                    raw[i]=row.eligible(j) ? row.raw()[j] : Double.NaN;
                    outcome[i]=row.eligible(j) ? row.cases()[j] : -1;
                }
                PgsCalibration.Model model;
                try {
                    model=PgsCalibration.fit(pcs,raw);
                } catch (IOException | IllegalArgumentException bad) {
                    throw new IOException(name+" calibration failed. "+bad.getMessage(),bad);
                }
                int p=model.location().length;
                if (model.convergence()!=0) {
                    unconverged++;
                    warnings.add(name+" BFGS reached the iteration limit. Last parameters retained as in P191. "
                            +"Treat the scores and deciles as provisional. Check conditioning, sample size and PC scales.");
                }
                if (model.rank()<p || model.used()<=2*p)
                    warnings.add(name+" has limited support for 22 parameters. Inspect rank and sample size before interpreting the fit.");
                double[] z=results[j];
                for (int i=0;i<n;i++) z[i]=model.adjusted(pcs[i],raw[i]);
                models.printRecord(name,model.used(),n-model.used(),model.rank(),model.loss(),model.evaluations(),
                        model.gradients(),model.convergence(),model.convergence()==0 ? "CONVERGED" : "ITERATION_LIMIT");
                for (int k=0;k<p;k++) coefficients.printRecord(name,k==0 ? "(Intercept)" : "PC"+k,
                        model.location()[k],model.logVariance()[k]);
                if (bins!=null) {
                    var groups=PgsDeciles.summarize(z,outcome);
                    int available=groups.stream().mapToInt(PgsDeciles.Bin::total).sum();
                    if (available!=model.used() || groups.size()<10)
                        warnings.add(name+" used "+available+" complete score and outcome pairs in "+groups.size()
                                +" deciles. Check missing outcomes and group sizes.");
                    for (var b:groups) bins.printRecord(name,b.decile(),b.mean(),b.cases(),b.total(),
                            b.prevalence(),b.se(),b.lower(),b.upper());
                }
            }
        }
        log.put("iteration_limit_models",unconverged);
        if (cohort.phenotypes) warnings.add("Review small cells before sharing deciles. Intervals use the study's unclipped normal approximation.");
        try (var table=output(dir,"calibrated.tsv",headers.toArray(String[]::new))) {
            Object[] record=new Object[headers.size()];
            for (int i=0;i<n;i++) {
                record[0]=rows.get(i).id();
                for (int j=0;j<TRAITS.size();j++) record[j+1]=Double.isNaN(results[j][i]) ? "NA" : results[j][i];
                table.printRecord(record);
            }
        }
        cohort.verify(log);
    }
}
