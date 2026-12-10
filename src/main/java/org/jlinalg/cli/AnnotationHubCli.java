/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class AnnotationHubCli {
    private AnnotationHubCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("Find versioned Bioconductor resources and export Ensembl transcript annotations");
            out.println("  annotationhub query --help            Search a local AnnotationHub catalog");
            out.println("  annotationhub tx2gene --help          Export transcript-to-gene mappings from an EnsDb");
            out.println("  annotationhub query-original --help   Query the original R AnnotationHub");
            out.println("  annotationhub fetch-original --help   Retrieve one resource using the original R package");
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (operation) {
            case "query", "tx2gene" -> AnnotationHubNativeCli.run(operation, tail, out, err);
            case "query-original", "fetch-original" -> AnnotationHubOriginalCli.run(operation, tail, out, err);
            default -> {
                err.println("FAIL2. Unknown annotationhub operation '" + operation + "'. Use annotationhub --help.");
                yield 2;
            }
        };
    }
}
