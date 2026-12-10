/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class Biobambam2Cli {
    private Biobambam2Cli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "--help", "-h").contains(args[0])) {
            out.println("biobambam2 adapter clipping and PCR duplicate marking");
            out.print(Biobambam2Capture.HELP);
            out.print(Biobambam2Clip.HELP);
            out.print(Biobambam2Original.HELP);
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "capture-pairs" -> Biobambam2Capture.run(tail, out, err);
            case "clip" -> Biobambam2Clip.run(tail, out, err);
            case "reset-original", "auxmerge-original", "find-original", "clip-original", "mark-original" -> Biobambam2Original.run(args[0], tail, out, err);
            default -> {
                err.println("FAIL2. Unknown biobambam2 operation " + args[0] + ". See biobambam2 --help.");
                yield 2;
            }
        };
    }
}
