/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class MatplotlibCli {
    private MatplotlibCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(MatplotlibOriginal.HELP);
            out.print(MatplotlibClusterAgreement.HELP);
            out.print(MatplotlibQtlDiscovery.HELP);
            out.print(MatplotlibNativeConcordance.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var allowed = switch (operation) {
                case "render-original" -> MatplotlibOriginal.OPTIONS;
                case "cluster-agreement" -> MatplotlibClusterAgreement.OPTIONS;
                case "qtl-discovery" -> MatplotlibQtlDiscovery.OPTIONS;
                case "spatial-concordance" -> MatplotlibNativeConcordance.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown Matplotlib operation " + operation);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("matplotlib",operation,opts,out,err,(dir,manifest,warnings) -> {
                switch (operation) {
                    case "render-original" -> MatplotlibOriginal.run(opts,dir,manifest,warnings);
                    case "cluster-agreement" -> MatplotlibClusterAgreement.run(opts,dir,manifest,warnings);
                    case "qtl-discovery" -> MatplotlibQtlDiscovery.run(opts,dir,manifest,warnings);
                    case "spatial-concordance" -> MatplotlibNativeConcordance.run(opts,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See matplotlib --help.");
            return 2;
        }
    }
}
