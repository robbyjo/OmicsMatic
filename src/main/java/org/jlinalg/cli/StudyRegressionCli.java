/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.StudyRegressionDesign.*;

/** Named model matrices and study-specific summaries for nominal, ordered and proportional outcomes. */
final class StudyRegressionCli {
    private StudyRegressionCli() {}

    private static final String HELP = """
            study-regression vgam --input TABLE.tsv[.gz] --out NEW --response AT --terms prs,age,sex
              --score prs --grid -1,0,1 --baseline negative [--factors sex] [--references sex=F]
              [--stratify sex] [--maxiter 100] [--id id]
              Fit a nominal multinomial logit. marginal.tsv averages predictions over all eligible
              rows at each specified score, with conditional delta-method intervals. --stratify
              adds separate fits within each level of a specified factor, omitting it in those fits.
            study-regression polr --input TABLE.tsv[.gz] --out NEW --response stage --levels low,mid,high
              --score prs --terms prs,age,sex [--factors sex] [--references sex=F] [--id id]
              Native proportional odds logit. Supply at least three levels from lowest to highest.
              Include the continuous score in --terms. thresholds.tsv supplies ordered cut points
              in place of an intercept. coefficients.tsv reports adjusted odds of a higher category
              per unit increase, with 95% Wald limits on the odds ratio scale. estimates.tsv contains
              the fitted probability for every category and eligible row.
            study-regression betareg --input TABLE.tsv[.gz] --out NEW --profile wgs|ffpe
              OR replace --profile with --response y --terms sample,patient,purity
              [--factors sample,patient] [--references sample=Bulk,patient=C531] [--extremes patient]
              [--id id] [--maxiter 100]
              [--boundary reject|xbetax] [--rscript PATH] [--library DIR] [--timeout SECONDS]
              With --boundary xbetax only, exact zero or one responses select the original R
              betareg 3.2-6 extended-support mixture. Supply Rscript, betareg, statmod and numDeriv.
              Missing runtimes skip with exit 3. Without endpoints both modes use native Java.
              Fit logit means for responses strictly between 0 and 1 with constant precision.
              The P137 profiles use the published WGS and FFPE tables and select patient extrema.
              VGAM and betareg include an intercept. Supply comma-separated names in model order.
              Factors default to the first sorted complete-case level. Review design.tsv,
              excluded.tsv, coefficients.tsv, estimates.tsv and WARNINGS.md. Missing model fields
              omit the row. On exit 3 restore the input or runtime. On exit 2 correct the data or model,
              then retry with a new destination. See docs/literature/study-regression.md.
            """ + StudyTrajectory.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            if (op.equals("trajectory")) return StudyTrajectory.run(Arrays.copyOfRange(args,1,args.length),out,err);
            var allowed = new HashSet<>(List.of("input","out","id","response","terms","factors","references"));
            allowed.addAll(switch (op) {
                case "vgam" -> List.of("baseline","score","grid","stratify","maxiter");
                case "polr" -> List.of("levels","score");
                case "betareg" -> List.of("profile","extremes","boundary","rscript","library","timeout","maxiter");
                default -> throw new IllegalArgumentException("Use vgam, polr, betareg or trajectory");
            });
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("study-regression",op,opts,out,err,(dir,manifest,warnings) -> {
                int limit = AnalysisFileSupport.positive(opts.getOrDefault("maxiter","100"),"maxiter");
                var spec = specification(opts);
                var data = read(spec,opts,dir,manifest,warnings);
                var matrix = design(spec,data,dir,!op.equals("polr"));
                switch (op) {
                    case "polr" -> StudyOrdered.fit(spec,matrix,opts,dir,manifest);
                    case "vgam" -> StudyRegressionModels.multinomial(spec,matrix,opts,dir,limit,manifest,warnings);
                    case "betareg" -> StudyRegressionModels.beta(spec,matrix,dir,limit,manifest,opts,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See study-regression --help.");
            return 2;
        }
    }
}
