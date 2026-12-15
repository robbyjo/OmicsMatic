/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class MetaforCli {
    private MetaforCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(MetaforNative.HELP);
            out.print(MetaforOriginal.HELP);
            return 0;
        }
        String operation = args[0];
        Set<String> accepted = switch (operation) {
            case "fit" -> MetaforNative.OPTIONS;
            case "fit-original" -> MetaforOriginal.OPTIONS;
            default -> null;
        };
        if (accepted == null) {
            err.println("FAIL2. Unknown metafor operation " + operation + ". See metafor --help.");
            return 2;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), accepted);
            return VariantScoreAnalysis.execute("metafor", operation, opts, out, err, (dir, manifest, warnings) -> {
                if (operation.equals("fit")) MetaforNative.run(opts, dir, manifest, warnings);
                else MetaforOriginal.run(opts, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See metafor --help.");
            return 2;
        }
    }
}
