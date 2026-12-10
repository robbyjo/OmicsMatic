/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class BamscaleCli {
    private BamscaleCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "--help", "-h").contains(args[0])) {
            out.println("BAMscale strand-specific END-seq coverage");
            out.println("  bamscale endseq --help           Native Java strand coverage");
            out.println("  bamscale endseq-original --help  Upstream BAMscale coverage and log2 tracks");
            return 0;
        }
        String[] options = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "endseq" -> BamscaleEndseq.run(options, out, err);
            case "endseq-original" -> BamscaleOriginal.run(options, out, err);
            default -> {
                err.println("FAIL2. Unknown BAMscale operation " + args[0] + ". See bamscale --help.");
                yield 2;
            }
        };
    }
}
