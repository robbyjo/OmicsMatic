/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class Readv2Cli {
    private Readv2Cli() {}
    static final String HELP = """
        readv2 kinship --bfile PREFIX --out NEW [--norm-method median|mean|max|value]
            [--norm-value NUMBER] [--window-size BP] [--window-est true|false] [--2pow true|false]
            Estimate human kinship from SNP-major PLINK BED, BIM and FAM with READv2 release 2.1.1.
            Pairwise mismatch uses half shares for diploid heterozygotes. The default is genome-wide
            P0 and a 5 Mb block jackknife. First-degree typing uses 20 Mb windows. Writes Read_Results.tsv,
            meansP0_AncientDNA_normalized_READv2, pair-diagnostics.tsv and READ.pdf for up to 1,000 pairs.
        """;
    static Map<String,String> options(String[] args, Set<String> allowed) {
        var expanded = new ArrayList<String>();
        for (int i = 0; i < args.length; i++) {
            expanded.add(args[i]);
            if ((args[i].equals("--window-est") || args[i].equals("--2pow"))
                    && (i + 1 == args.length || args[i + 1].startsWith("--"))) expanded.add("true");
        }
        return FollowupSupport.options(expanded.toArray(String[]::new), allowed);
    }
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("-h","--help","help").contains(args[0])) {
            out.println(HELP);
            out.print(Readv2Original.HELP);
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("original")) return Readv2Original.run(rest,out,err);
        if (!args[0].equals("kinship")) {
            err.println("FAIL2. Unknown readv2 command. See readv2 --help.");
            return 2;
        }
        if (rest.length == 1 && Set.of("--help","-h").contains(rest[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(rest,Set.of("bfile","out","norm-method","norm-value","window-size","window-est","2pow"));
            return VariantScoreAnalysis.execute("READv2","kinship",opts,out,err,
                    (dir,manifest,warnings) -> Readv2Kinship.run(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See readv2 kinship --help.");
            return 2;
        }
    }
}
