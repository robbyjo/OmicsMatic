/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class Bowtie1Cli {
    private Bowtie1Cli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || help(args[0])) {
            out.print(Bowtie1RiboAlign.HELP);
            out.print(Bowtie1Inspect.HELP);
            out.print(Bowtie1Original.HELP);
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "ribo-align" -> Bowtie1RiboAlign.run(tail, out, err);
            case "inspect" -> Bowtie1Inspect.run(tail, out, err);
            case "build-original", "align-original", "inspect-original" -> Bowtie1Original.run(args[0], tail, out, err);
            default -> {
                err.println("FAIL2. Unknown Bowtie 1 operation " + args[0] + ". See bowtie1 --help.");
                yield 2;
            }
        };
    }

    static boolean help(String arg) { return arg.equals("--help") || arg.equals("-h") || arg.equals("help"); }
}
