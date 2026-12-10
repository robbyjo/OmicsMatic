/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class KernelShapCli {
    private KernelShapCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("Model-agnostic Kernel SHAP attributions for predictions");
            out.println("  kernelshap summarize --help          Summarize signed feature groups and rank mean absolute SHAP");
            out.println("  kernelshap explain --help            Compute native Java Kernel SHAP");
            out.println("  kernelshap explain-original --help   Run the original R kernelshap package");
            return 0;
        }
        String[] flags = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "summarize" -> KernelShapSummaryCli.run(flags, out, err);
            case "explain" -> KernelShapNativeCli.run(flags, out, err);
            case "explain-original" -> KernelShapOriginalCli.run(flags, out, err);
            default -> {
                err.println("FAIL2. Unknown kernelshap operation '" + args[0] + "'. Use kernelshap --help.");
                yield 2;
            }
        };
    }
}
