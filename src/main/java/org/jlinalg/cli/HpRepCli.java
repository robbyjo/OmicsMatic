/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

/** Chromosome-wise reproducibility of HiChIP and PLAC-seq libraries. */
final class HpRepCli {
    private HpRepCli() {}

    static int run(String[] arguments, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(arguments)
                .filter(arg -> !arg.equals("--no-config") && !arg.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("HPRep chromatin contact reproducibility");
            out.println("  hprep anchors --help   Generate HPRep anchor bins from BED peaks in Java.");
            out.println("  hprep score --help     Score normalized contacts in Java using a fixed or trained smoothing width.");
            out.println("  hprep original-normalize --help  Fit original HPRep bias models to MAPS contact tables.");
            out.println("  hprep original --help  Train the width and score normalized contacts with the original R workflow.");
            return 0;
        }
        return switch (args[0]) {
            case "anchors" -> HpRepAnchors.run(Arrays.copyOfRange(args,1,args.length),out,err);
            case "score" -> HpRepNative.run(args, out, err);
            case "original-normalize" -> HpRepOriginal.normalize(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "original" -> HpRepOriginal.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            default -> {
                err.println("FAIL2. Unknown HPRep operation. Run hprep --help for the available commands.");
                yield 2;
            }
        };
    }
}
