/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class SemopyCli {
    private SemopyCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || help(args[0])) {
            out.println("semopy structural equation models and mediation");
            out.print(SemopyPaths.HELP);
            out.print(SemopyOriginalCli.HELP);
            return 0;
        }
        String[] options = Arrays.copyOfRange(args, 1, args.length);
        boolean showHelp = options.length == 0 || (options.length == 1 && help(options[0]));
        switch (args[0]) {
            case "paths" -> {
                if (!showHelp) return SemopyPaths.run(options, out, err);
                out.print(SemopyPaths.HELP);
            }
            case "fit-original" -> {
                if (!showHelp) return SemopyOriginalCli.run(options, out, err);
                out.print(SemopyOriginalCli.HELP);
            }
            default -> {
                err.println("FAIL2. Unknown semopy operation '" + args[0] + "'. See semopy --help.");
                return 2;
            }
        }
        return 0;
    }

    private static boolean help(String value) {
        return value.equals("--help") || value.equals("-h") || value.equals("help");
    }
}
