/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class SaintExpressCli {
    private SaintExpressCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("""
                    Score affinity-purification mass spectrometry spectral counts using negative controls
                      saintexpress prepare --help         Convert a count matrix and run design into three input files
                      saintexpress score --help           Fit the spectral-count model in Java
                      saintexpress score-original --help  Fit the original SAINTexpress 3.6.1 model
                      saintexpress select --help          Apply an inclusive Bayesian FDR threshold to a results table
                    """.stripTrailing());
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "prepare" -> SaintExpressPrepareCli.run(tail, out, err);
            case "score" -> SaintExpressNativeCli.run(tail, out, err);
            case "score-original" -> SaintExpressOriginalCli.run(tail, out, err);
            case "select" -> SaintExpressSelectCli.run(tail, out, err);
            default -> {
                err.println("FAIL2. Unknown SAINTexpress command '" + args[0] + "'. Use saintexpress --help.");
                yield 2;
            }
        };
    }
}
