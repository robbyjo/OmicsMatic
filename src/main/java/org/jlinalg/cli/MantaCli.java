/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class MantaCli {
    static final String HELP = """
            manta review-loci --vcf calls.vcf.gz --targets loci.bed --out NEW
                [--filter pass|all] [--match breakpoints|span] [--coordinates point|confidence]
                BED4 columns: contig, 0-based start, exclusive end, label.
                Output: candidates.vcf, evidence.tsv, matches.tsv, support.tsv, summary.tsv.
            manta review-bedpe --input published.tsv --targets BED4 --out NEW
                Review named BEDPE endpoint intervals from the authors. IDs may repeat.
            manta read-frequency --input counts.tsv --support-column NAME --ref-a-column NAME
                --ref-b-column NAME --out NEW [--reported-column NAME]
                Computes junction support / (junction support + mean reference support at the two ends).
                Inspect results.tsv for untestable rows and differences from reported values.
            """ + MantaOriginal.HELP;
    private MantaCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (op.equals("original-call")) return MantaOriginal.run(op, rest, out, err);
        try {
            Set<String> keys = switch (op) {
                case "review-loci" -> Set.of("vcf","targets","out","filter","match","coordinates");
                case "review-bedpe" -> Set.of("input","targets","out");
                case "read-frequency" -> Set.of("input","support-column","ref-a-column","ref-b-column","reported-column","out");
                default -> throw new IllegalArgumentException("Unknown Manta operation " + op);
            };
            Map<String,String> opt = FollowupSupport.options(rest, keys);
            return VariantScoreAnalysis.execute("manta", op, opt, out, err, (work, manifest, warnings) -> {
                if (op.equals("review-loci")) MantaReview.run(opt, work, manifest, warnings);
                else if (op.equals("review-bedpe")) MantaBedpe.run(opt, work, manifest, warnings);
                else MantaFrequency.run(opt, work, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See manta --help.");
            return 2;
        }
    }
    static Path input(Map<String,String> opt, String name, Map<String,Object> manifest) throws IOException {
        Path path = Path.of(FollowupSupport.required(opt, name));
        manifest.put(name + "_sha256", FollowupSupport.hash(path));
        return path;
    }
}
