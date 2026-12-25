/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

/** Native single-model coefficient plots for existing regression tables. */
final class JtoolsCli {
    private JtoolsCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("help")) {
            out.println("""
                jtools plot-summs --input coefficients.tsv --out NEW
                  [--component mean] [--terms labels.tsv | --omit term1,term2]
                  [--level 0.95] [--exp true] [--title TEXT]
                jtools plot-summs --input coefficients.tsv --profile wgs|ffpe --out NEW
                  [--view range|main|full] [--title TEXT]
                Use one model with term, estimate and se columns. If component is present, default to mean.
                --terms is an ordered TSV with term and label columns. Repeated labels share a row.
                --omit replaces the default intercept omissions. The intervals are normal Wald intervals.
                Profiles follow the P137 Fig. 5 selections. Range adds fitted patient extrema.
                Read plot.tsv, plot.svg and any WARNINGS.md. See docs/literature/jtools.md.
                Exit 3 skips missing input. Exit 2 means check the schema, plot options and output directory.
                """);
            return 0;
        }
        try {
            if (!args[0].equals("plot-summs")) throw new IllegalArgumentException("Expected plot-summs");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","out","terms","omit","component","level","exp","profile","view","title"));
            return VariantScoreAnalysis.execute("jtools","plot-summs",options,out,err,
                    (dir,manifest,warnings) -> JtoolsCoefficients.run(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See jtools --help.");
            return 2;
        }
    }
}
