/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class ZcallCli {
    private ZcallCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("original"))
            return ZcallOriginal.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(ZcallCaller.HELP);
            out.print(ZcallGtc.HELP);
            out.print(ZcallCalibration.HELP);
            out.println("zcall original --help  Run the user-supplied Sanger zCall v0.4.5 distribution.");
            return 0;
        }
        String op = args[0];
        try {
            var keys = switch (op) {
                case "call" -> ZcallCaller.OPTIONS;
                case "call-gtc" -> ZcallGtc.OPTIONS;
                case "calibrate" -> ZcallCalibration.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown zCall operation " + op);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("zcall", op, options, out, err, (dir, manifest, warnings) -> {
                switch (op) {
                    case "call" -> ZcallCaller.run(options, dir, manifest, warnings);
                    case "call-gtc" -> ZcallGtc.run(options, dir, manifest, warnings);
                    case "calibrate" -> ZcallCalibration.run(options, dir, manifest, warnings);
                    default -> throw new IllegalArgumentException(op);
                }
            });
        } catch (IllegalArgumentException invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See zcall --help.");
            return 2;
        }
    }
}
