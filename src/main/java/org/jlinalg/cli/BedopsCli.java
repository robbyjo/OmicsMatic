/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.Arrays;
import java.util.Locale;
import java.util.Set;

final class BedopsCli {
    private static final String HELP = """
            bedops wig2bed --input SIGNAL.wig[.gz] --out NEW
              [--zero-indexed false|true] [--do-not-sort false|true]
              Reads fixedStep, variableStep and chr-prefixed bedGraph. Writes converted.bed.
            bedops bedmap --reference REF.bed[.gz] --map MAP.bed[.gz] --operations echo,sum --out NEW
              [--range N | --bp-ovr N] [--precision 6] [--delimiter | or tab] [--skip-unmapped false|true]
              Inputs must be BEDOPS-sorted. Supported operations: echo, echo-map-id, count, indicator,
              bases, bases-uniq, bases-uniq-f, mean, wmean, sum, min, max, median. Writes mapped.tsv.
            bedops everything | closest-features --help
            bedops wig2bed-original | bedmap-original | everything-original | closest-features-original --help
            """;

    private BedopsCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        String op = args.length == 0 ? "" : args[0];
        if (Set.of("wig2bed-original","bedmap-original","everything-original","closest-features-original").contains(op))
            return BedopsOriginal.run(args,out,err);
        if (Set.of("everything","closest-features").contains(op)) return BedopsNeighbors.run(args,out,err);
        if (op.isEmpty() || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean wig = op.equals("wig2bed");
            if (!wig && !op.equals("bedmap")) throw new IllegalArgumentException("Unknown BEDOPS operation " + op);
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), wig
                    ? Set.of("input","out","zero-indexed","do-not-sort")
                    : Set.of("reference","map","out","operations","precision","delimiter","range","bp-ovr","skip-unmapped"));
            return VariantScoreAnalysis.execute("bedops",op,options,out,err,(work,manifest,warnings)-> {
                if (wig) BedopsWig.convert(work,options,manifest,warnings);
                else BedopsMap.map(work,options,manifest,warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bedops --help.");
            return 2;
        }
    }

    static DecimalFormat fixedFormat(int precision) {
        DecimalFormat format = new DecimalFormat("0",DecimalFormatSymbols.getInstance(Locale.ROOT));
        format.setGroupingUsed(false);
        format.setMinimumFractionDigits(precision);
        format.setMaximumFractionDigits(precision);
        return format;
    }
}
