/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native mitochondrial contamination counts and Gibbs sampler, and configured upstream runtime. */
final class ContamMixCli {
    private ContamMixCli() {}
    static final String HELP = """
            contammix counts --bam MITO.sam|MITO.bam --alignment genomes.fa --out NEW
              [--consensus FASTA_ID] [--min-mapq 30] [--min-baseq 30] [--trim-bases 0]
              [--transversions-only false]. Writes upstream-compatible per-read counts.mn.
            contammix estimate --mn counts.mn --out NEW [--iterations 50000] [--chains 3]
              [--alpha 0.1] [--seed 1] [--record-all false]. Serial R-profile Gibbs chains.
              Writes trace.tsv and summary.tsv. Authentic is the first genome; inspect warnings.
            contammix original --help
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (operation.equals("original")) return ContamMixOriginal.run(tail, out, err);
        if (!Set.of("counts", "estimate").contains(operation)) {
            err.println("FAIL2. Unknown operation. See contammix --help.");
            return 2;
        }
        if (tail.length == 1 && Set.of("--help", "-h", "help").contains(tail[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean counts = operation.equals("counts");
            Set<String> allowed = counts
                    ? Set.of("out", "bam", "alignment", "consensus", "min-mapq", "min-baseq", "trim-bases", "transversions-only")
                    : Set.of("out", "mn", "iterations", "chains", "alpha", "seed", "record-all");
            var options = FollowupSupport.options(tail, allowed);
            return VariantScoreAnalysis.execute("contamMix", operation, options, out, err, (dir, manifest, warnings) -> {
                List<String> inputs = counts ? List.of("bam", "alignment") : List.of("mn");
                for (String key : inputs) {
                    Path path = input(options, key);
                    if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " " + path);
                    manifest.put(key + "_sha256", FollowupSupport.hash(path));
                }
                manifest.put("source_revision", "plfjohnson/contamMix@46c2b9c9fa82c2507f2b084f0b37d862a0825f4b");
                if (counts) ContamMixCounts.run(options, dir, manifest, warnings);
                else ContamMixSampler.run(options, dir, manifest, warnings);
                for (String key : inputs) {
                    if (!manifest.get(key + "_sha256").equals(FollowupSupport.hash(input(options, key))))
                        throw new IOException("Input changed while processing --" + key);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See contammix --help.");
            return 2;
        }
    }
    static Path input(Map<String,String> options, String key) {
        return Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
    }
}
