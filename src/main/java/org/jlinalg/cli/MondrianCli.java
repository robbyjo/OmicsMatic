/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

/** Mondrian single-cell WDL workflows and human DLP+ study evidence. */
final class MondrianCli {
    private MondrianCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(a -> !a.equals("--no-log") && !a.equals("--no-config"))
                .toArray(String[]::new);
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.println("Mondrian workflows for single-cell whole-genome sequencing");
            out.println("  mondrian run --help          Run the original alignment or DeStruct breakpoint WDL.");
            out.println("  mondrian manifest --help     Inspect workflow file roles, cell IDs and sample inputs.");
            out.println("  mondrian cell-counts --help  Count breakpoint-supporting reads per cell.");
            out.println("  mondrian vcf-records --help  Convert DeStruct breakpoints into VCF records.");
            out.println("  mondrian bam-audit --help    Inspect BAM headers and mapped read metadata.");
            out.println("  mondrian study --help        Build and verify the four-population P011 run inventory.");
            return 0;
        }
        return switch (args[0]) {
            case "run" -> MondrianUpstream.run(args, out, err);
            case "manifest", "cell-counts", "vcf-records" -> MondrianNative.run(args, out, err);
            case "bam-audit" -> MondrianBamAudit.run(args, out, err);
            case "study" -> MondrianStudy.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown Mondrian operation. Run mondrian --help.");
                yield 2;
            }
        };
    }
}
