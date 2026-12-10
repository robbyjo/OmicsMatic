/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class RTrackLiftCli {
    private RTrackLiftCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(arg -> !arg.equals("--no-config") && !arg.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || Set.of("help","-h","--help").contains(args[0])) {
            out.print("""
                    Bioconductor liftOver workflow for genomic ranges and GWAS coordinates
                      liftover-r ranges --help            Map one-based closed intervals in Java
                      liftover-r ranges-original --help   Map intervals using the original rtracklayer engine
                      liftover-r catalog-original --help  Convert a GRCh38 GWAS Catalog object to hg19
                    Use a chain in the input-to-output direction. counts.tsv retains zero and multiple hits.
                    """);
            return 0;
        }
        var tail = Arrays.copyOfRange(args,1,args.length);
        return switch (args[0]) {
            case "ranges" -> RTrackLiftNativeCli.run(args,out,err);
            case "ranges-original" -> RTrackLiftOriginalCli.run(tail,out,err);
            case "catalog-original" -> RTrackLiftCatalogCli.run(tail,out,err);
            default -> {
                err.println("FAIL2. Unknown liftover-r operation '" + args[0] + "'. See liftover-r --help.");
                yield 2;
            }
        };
    }
}
