/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class Lme4Cli {
    private Lme4Cli() {}
    private static final String HELP="""
            lme4 fit --input MODEL.tsv --family gaussian|binomial --formula "y ~ x + (1 | family)" --out NEW
              Native random-intercept mixed model. Categorical predictors use sorted treatment levels.
              Gaussian defaults to REML. Use --reml false for ML or --df-method satterthwaite for denominator df and P values.
              Request confidence-intervals.tsv with --interval-method residual-t|satterthwaite [--conf-level 0.95].
              Binomial defaults to the Laplace likelihood (--n-agq 1). A larger fixed node count uses adaptive Gauss-Hermite quadrature.
              Grouped binomial outcomes accept cbind(success,failure) or cbind(success,total-success). Supply positive prior weights via --weights COLUMN.
              fitted.tsv reports conditional fitted values and residuals for retained input rows (1-based).
            lme4 plot-model --input MODEL.tsv --formula "y ~ x + (1 | donor)" --out NEW
              Gaussian coefficient forest (forest.svg and forest.tsv). Default intervals use residual df and stars use Satterthwaite tests.
              --terms term1,term2 sets top-to-bottom order. Default order follows the fitted non-intercept terms.
              Choose --interval-method satterthwaite for term-specific intervals. --conf-level sets a two-sided level (default 0.95).
            lme4 fit-original --input MODEL.tsv --family gaussian|binomial|poisson|negative-binomial --formula "y ~ x + (1 | family)" --out NEW
              Use an installed R lme4 for a broader formula, random slopes, crossed groups or optimizer-specific behavior.
              Poisson glmer and negative-binomial glmer.nb use a log link. Use offset(log(exposure)) in the formula for rates.
              Request lme4 single-model sequential Gaussian ANOVA with --anova true. Inspect anova.tsv for each fixed term.
              count-inference.tsv reports Wald z tests. random-effects.tsv contains conditional modes. runtime.json gives fitted NB theta.
              Additional options: --rscript PATH --expected-version VERSION --optimizer NAME --maxfun N --calc-derivs true|false --timeout SECONDS.
              --df-method satterthwaite requires lmerTest in the selected R library.
              Inspect runtime.json, analysis-status.json and WARNINGS.md. Restore prerequisites after a SKIP3 and correct the input or settings after a FAIL2.
            """;
    static int run(String[] args,PrintStream out,PrintStream err){
        if(args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")){
            out.print(HELP);return 0;
        }
        try{
            String op=args[0];
            if(!Set.of("fit","fit-original","plot-model").contains(op)) throw new IOException("Unknown lme4 operation "+op);
            boolean original=op.equals("fit-original");
            Set<String> allowed=new HashSet<>(Set.of("input","out","family","formula","reml","weights","n-agq","df-method"));
            boolean forest=op.equals("plot-model");
            if(!original) allowed.addAll(Set.of("interval-method","conf-level"));
            if(forest) allowed.add("terms");
            if(original) allowed.addAll(Set.of("rscript","expected-version","optimizer","maxfun","calc-derivs","timeout","anova"));
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("lme4",op,opts,out,err,(dir,manifest,warnings)->{
                Path input=Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
                if(!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Supply the model TSV at "+input);
                String digest=FollowupSupport.hash(input);manifest.put("input_sha256",digest);
                if(original) Lme4Original.run(opts,input,dir,manifest,warnings);
                else Lme4Native.run(opts,input,dir,manifest,warnings,forest);
                if(!digest.equals(FollowupSupport.hash(input))) throw new IOException("The input changed during the fit. Restore a stable table and rerun.");
            });
        } catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See lme4 --help.");return 2;}
    }
}
