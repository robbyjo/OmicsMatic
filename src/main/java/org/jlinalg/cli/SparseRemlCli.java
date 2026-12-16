/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.SparseRemlFit.Model;

/** Quantitative relative-based variance components and delta-method uncertainty for R038. */
final class SparseRemlCli {
    private SparseRemlCli() {}

    private static final String HELP = """
            sparse-reml --grm PREFIX --pheno FILE --model AAE|AME|AE|ACE --out NEW
              [--covar FILE] [--algorithm ML|AI-REML] [--threshold paper|source]
              [--max-iterations 50] [--tolerance 1e-6]
            Native Java. Read PREFIX.grm.id (FID IID), PREFIX.grm.sp (zero-based i j value),
            headerless FID IID quantitative_trait and optional FID IID covariate... tables.
            Match literal IID alone. Encode missing data as NA. An intercept is included.
            R038 uses ML (default) with AAE or AME. The R function defaults to AI-REML.
            Keep off-diagonals >0.05 (paper, default) or >=0.05 (source) and <2.
            Read results.tsv, components.tsv, covariance.tsv, fixed.tsv, history.tsv and WARNINGS.md.
            SKIP3. Restore missing inputs. FAIL2. Check GRM, rank and convergence.
            See docs/sparse-reml.md for model denominators, warnings and reproducibility.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("grm","pheno","covar","model","algorithm",
                    "threshold","max-iterations","tolerance","out"));
            return VariantScoreAnalysis.execute("sparse-reml","fit",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sparse-reml --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        String value = FollowupSupport.required(opts,"model");
        Model model;
        try { model = Model.valueOf(value); }
        catch (IllegalArgumentException ex) { throw new IOException("Choose --model AAE, AME, AE or ACE"); }
        String algorithm = opts.getOrDefault("algorithm","ML");
        String policy = opts.getOrDefault("threshold","paper");
        if (!Set.of("ML","AI-REML").contains(algorithm)) throw new IOException("Choose ML or AI-REML");
        if (!Set.of("paper","source").contains(policy)) throw new IOException("Choose --threshold paper or source");
        double tol = FollowupSupport.number(opts,"tolerance",1e-6);
        if (tol <= 0 || tol >= 1) throw new IOException("Choose --tolerance between zero and one, exclusive");
        int max = FollowupSupport.integer(opts,"max-iterations",50,2,Integer.MAX_VALUE);
        manifest.put("settings",Map.of("model",model.name(),"algorithm",algorithm,"threshold",policy,
                "max_iterations",max,"tolerance",tol,"matching","IID","em_steps",1));
        var panel = SparseRemlData.read(opts,manifest,warnings,policy.equals("source"));
        var fit = new SparseRemlFit(panel,model).fit(algorithm.equals("AI-REML"),max,tol);
        double[] theta = fit.components();
        double[][] cov = fit.covariance();
        double total = 0, totalVar = 0;
        for (int j = 0; j < theta.length; j++) {
            if (theta[j] < 0) warnings.add("Negative unconstrained component " + model.names[j]
                    + ". Review model fit and uncertainty before interpreting proportions.");
            if (!model.inTotal(j)) continue;
            total += theta[j];
            for (int l = 0; l < theta.length; l++) if (model.inTotal(l)) totalVar += cov[j][l];
        }
        if (!(total > 0 && Double.isFinite(total))) throw new IOException("Invalid phenotypic variance");
        if (theta[0] > total) warnings.add("Additive heritability exceeds one. Check the unconstrained component fit.");
        double[] se = new double[theta.length];
        for (int j = 0; j < theta.length-1; j++) {
            if (!model.inTotal(j)) continue;
            double var = 0;
            for (int a = 0; a < theta.length; a++) {
                for (int b = 0; b < theta.length; b++) {
                    double gradA = ((a==j ? 1 : 0) - (model.inTotal(a) ? theta[j]/total : 0))/total;
                    double gradB = ((b==j ? 1 : 0) - (model.inTotal(b) ? theta[j]/total : 0))/total;
                    var += gradA*cov[a][b]*gradB;
                }
            }
            se[j] = standardError(var);
        }
        int n = panel.y().length, params = fit.beta().length + theta.length;
        int iterations = fit.steps().size();
        double ll = fit.steps().get(iterations-1).logLik();
        double diff = Math.abs(ll-fit.steps().get(iterations-2).logLik());
        try (var results = output(dir,"results.tsv","model","algorithm","n","pairs","parameters",
                "iterations","log_likelihood","delta_log_likelihood","aic","bic",
                "phenotypic_variance","phenotypic_se","h2","h2_se")) {
            results.printRecord(model.name(),algorithm,n,panel.edges().size()-n,params,iterations,ll,diff,
                    -2*ll+2*params,-2*ll+Math.log(n)*params,total,standardError(totalVar),theta[0]/total,se[0]);
        }
        try (var components = output(dir,"components.tsv","component","estimate","se","in_variance","fraction","fraction_se");
             var covariance = output(dir,"covariance.tsv","component1","component2","covariance")) {
            for (int i = 0; i < theta.length; i++) {
                boolean fraction = i < theta.length-1 && model.inTotal(i);
                components.printRecord(model.names[i],theta[i],standardError(cov[i][i]),model.inTotal(i),
                        fraction ? theta[i]/total : "NA",fraction ? se[i] : "NA");
                for (int j = 0; j < theta.length; j++)
                    covariance.printRecord(model.names[i],model.names[j],cov[i][j]);
            }
        }
        try (var fixed = output(dir,"fixed.tsv","term","estimate")) {
            for (int j = 0; j < fit.beta().length; j++)
                fixed.printRecord(j == 0 ? "intercept" : "X"+j,fit.beta()[j]);
        }
        try (var history = output(dir,"history.tsv","iteration","log_likelihood","component","estimate")) {
            for (int j = 0; j < iterations; j++) {
                var step = fit.steps().get(j);
                for (int l = 0; l < theta.length; l++)
                    history.printRecord(j+1,step.logLik(),model.names[l],step.components()[l]);
            }
        }
    }

    private static double standardError(double variance) throws IOException {
        if (!Double.isFinite(variance) || variance < 0)
            throw new IOException("Invalid uncertainty. Check component identifiability");
        return Math.sqrt(variance);
    }
}
