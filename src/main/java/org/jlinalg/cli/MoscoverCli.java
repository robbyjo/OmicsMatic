/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class MoscoverCli {
    private MoscoverCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        // These project-wide switches need no further work in a transaction-only command.
        args = Arrays.stream(args).filter(arg -> !arg.equals("--no-config") && !arg.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.print("""
                    MosCoverY estimates mosaic loss of chromosome Y from human exome coverage.
                      moscovery select-targets --help       Select capture intervals in single-copy Y genes
                      moscovery match-controls --help       Match autosomal controls by sequence GC and length
                      mosdepth coverage --help              Measure regional median depths from an alignment
                      moscovery normalize --help            Normalize Y targets by matched autosomal depth
                      moscovery normalize-original --help   Run the authors' normalization script in R
                      moscovery estimate --help             Estimate calls and cell fractions within a batch
                      moscovery estimate-original --help    Evaluate the authors' released R calculations
                    Supply a capture-kit-specific panel. Process each sequencing batch separately.
                    """);
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "select-targets", "match-controls" -> MoscoverPanelCli.run(args[0], tail, out, err);
            case "normalize", "estimate" -> MoscoverNativeCli.run(args, out, err);
            case "normalize-original", "estimate-original" -> MoscoverOriginalCli.run(args[0], tail, out, err);
            default -> {
                err.println("FAIL2. Unknown MosCoverY operation '" + args[0] + "'. See moscovery --help.");
                yield 2;
            }
        };
    }
}
