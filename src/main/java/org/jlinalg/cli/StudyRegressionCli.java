/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.StudyRegressionDesign.*;

/** Named model matrices and study-specific summaries for nominal and proportional outcomes. */
final class StudyRegressionCli {
    private StudyRegressionCli() {}

    private static final String HELP = """
            study-regression vgam --input TABLE.tsv[.gz] --out NEW --response AT --terms prs,age,sex
              --score prs --grid -1,0,1 --baseline negative [--factors sex] [--references sex=F]
              [--stratify sex] [--maxiter 100] [--id id]
              Fit a nominal multinomial logit. marginal.tsv averages predictions over all eligible
              rows at each specified score, with conditional delta-method intervals. --stratify
              adds separate fits within each level of a specified factor, omitting it in those fits.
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
              Both commands include an intercept. Supply comma-separated names in model order.
              Factors default to the first sorted complete-case level. Review design.tsv,
              excluded.tsv, coefficients.tsv, estimates.tsv and WARNINGS.md. Missing model fields
              omit the row. On exit 3 restore the input or runtime. On exit 2 correct the data or model,
              then retry with a new destination. See docs/literature/study-regression.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean vgam = op.equals("vgam");
            if (!vgam && !op.equals("betareg")) throw new IllegalArgumentException("Use vgam or betareg");
            var allowed = new HashSet<>(List.of("input","out","id","response","terms","factors","references","maxiter"));
            allowed.addAll(vgam ? List.of("baseline","score","grid","stratify") : List.of("profile","extremes","boundary","rscript","library","timeout"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("study-regression",op,opts,out,err,(dir,manifest,warnings) -> {
                int limit = AnalysisFileSupport.positive(opts.getOrDefault("maxiter","100"),"maxiter");
                var spec = specification(opts);
                var data = read(spec,opts,dir,manifest,warnings);
                var matrix = design(spec,data,dir);
                if (vgam) StudyRegressionModels.multinomial(spec,matrix,opts,dir,limit,manifest,warnings);
                else StudyRegressionModels.beta(spec,matrix,dir,limit,manifest,opts,warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See study-regression --help.");
            return 2;
        }
    }
}
