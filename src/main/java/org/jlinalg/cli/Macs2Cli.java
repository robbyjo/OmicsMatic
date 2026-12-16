/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class Macs2Cli {
    private Macs2Cli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.print(Macs2CallpeakOriginal.HELP);
            return 0;
        }
        if (args[0].equals("callpeak-original"))
            return Macs2CallpeakOriginal.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        err.println("FAIL2. Unknown MACS2 operation " + args[0] + ". See macs2 --help.");
        return 2;
    }
}
