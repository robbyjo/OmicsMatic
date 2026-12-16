/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Set;

final class Hapgen2Native {
    private Hapgen2Native() {}

    static final String HELP = """
            hapgen2 prepare --vcf FILE --samples IDS.txt [--variants IDS.txt] [--map OXFORD.map] --out NEW
              Prepare one autosomal, diploid, phased SNP panel. IDs are one per line. Selected samples retain VCF order.
              Writes panel.haps, panel.legend, panel.sample, and optionally an interpolated panel.map.
            hapgen2 audit --haps FILE --legend FILE [--comparison-haps FILE --comparison-legend FILE] [--ld-window N] --out NEW
              Compute genotype/allele counts and LD on ordered phased haplotypes. Window in marker steps (default 1).
              frequencies.tsv and ld.tsv use panel labels primary and comparison. Reversed allele labels are aligned explicitly.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            boolean prepare = args[0].equals("prepare");
            if (!prepare && !args[0].equals("audit")) throw new IOException("Unknown HAPGEN2 operation");
            var allowed = prepare ? Set.of("vcf","samples","variants","map","out")
                    : Set.of("haps","legend","comparison-haps","comparison-legend","ld-window","out");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("hapgen2",args[0],opts,out,err,(dir,manifest,warnings)->{
                if (prepare) Hapgen2Panel.prepare(opts,dir,manifest,warnings);
                else Hapgen2Audit.audit(opts,dir,manifest,warnings);
                for (String key : allowed) {
                    if (!key.equals("out") && !key.equals("ld-window") && opts.containsKey(key))
                        manifest.put(key.replace('-','_') + "_sha256", FollowupSupport.hash(Path.of(opts.get(key))));
                }
            });
        } catch (Exception ex) { err.println("FAIL2. " + ex.getMessage() + ". See hapgen2 --help."); return 2; }
    }
}
