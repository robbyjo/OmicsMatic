/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.FollowupSupport.options;

final class PsychCli {
    private PsychCli() {}
    private static final String HELP = """
            psych kmo --input S.tsv --out NEW
            psych fa --input S.tsv --factors kaiser|K --out NEW [--cutoff 0.30] [--observations N]
            psych mediate --input data.tsv --outcome Y --exposure X --mediator M --out NEW
                [--adjust Z1,Z2] [--iterations 500] [--seed 125]
            psych polychoric --input ordinal.tsv --out NEW [--columns A,B,C] [--correct 0.5]
              Native Java. For fa and kmo supply a positive-definite matrix with a trait or id
              header and identical row and column order. Covariances are standardized first.
              ML factors use oblimin. Kaiser counts correlation eigenvalues strictly above 1.
              Mediation uses raw complete observations and one linear mediator. For polychoric
              use ordinal integers, NA for missing, and up to eight categories per variable.
              Read WARNINGS.md and docs/literature/psych.md before interpreting results.
              SKIP3 restore missing inputs. FAIL2 correct data or options. Retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> allowed = new HashSet<>(Set.of("input", "out"));
            switch (op) {
                case "kmo" -> { }
                case "fa" -> Collections.addAll(allowed, "factors", "cutoff", "observations");
                case "polychoric" -> Collections.addAll(allowed, "columns", "correct");
                case "mediate" -> Collections.addAll(allowed, "exposure", "mediator", "outcome", "adjust", "iterations", "seed");
                default -> throw new IllegalArgumentException("Unknown psych operation " + op);
            }
            var opts = options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("psych", op, opts, out, err, (dir, meta, warnings) -> {
                if (!opts.containsKey("input")) throw new VariantScoreAnalysis.Unavailable("Supply --input");
                var pin = input(opts, "input");
                meta.put("input_sha256", pin.sha256());
                switch (op) {
                    case "kmo", "fa" -> PsychFactors.run(op, pin.path(), dir, opts, meta, warnings);
                    case "polychoric" -> PsychOrdinal.run(pin.path(), dir, opts, meta, warnings);
                    case "mediate" -> PsychMediate.run(pin.path(), dir, opts, meta, warnings);
                }
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See psych --help.");
            return 2;
        }
    }
}
