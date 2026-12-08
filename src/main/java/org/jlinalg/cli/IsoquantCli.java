/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class IsoquantCli {
    private IsoquantCli() {}
    static final String HELP = """
        isoquant model-counts --mapping transcript_model_reads.tsv[.gz] --out NEW
            [--strategy unique_only|with_ambiguous|unique_splicing_consistent|unique_inconsistent|all]
            Allocate unique or fractional reads to observed transcript models. The default is unique_only.
            Keep original mapping order. Use --check-counts FILE to verify against original feature counts.
            For read IDs shared across blocks without an unassigned tail, add the original scope column.
        isoquant tpm --counts feature_counts.tsv[.gz] --out NEW [--grouped true|false]
            Both commands accept --normalization-method simple|usable_reads (default simple).
            For ungrouped usable_reads with tpm, supply --stats feature_counts.tsv.stats or --usable-reads N.
            Grouped TPM uses each count column's sum. Use --grouped true for a single group named count.
        """ + IsoquantOriginal.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) { out.print(HELP); return 0; }
        String operation = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (operation.equals("original")) return IsoquantOriginal.run(rest, out, err);
        try {
            Set<String> keys = switch (operation) {
                case "model-counts" -> Set.of("mapping", "check-counts", "strategy", "normalization-method", "out");
                case "tpm" -> Set.of("counts", "stats", "usable-reads", "normalization-method", "grouped", "out");
                default -> throw new IllegalArgumentException("Unknown IsoQuant operation " + operation);
            };
            if (rest.length == 1 && rest[0].equals("--help")) { out.print(HELP); return 0; }
            var options = FollowupSupport.options(rest, keys);
            return VariantScoreAnalysis.execute("IsoQuant", operation, options, out, err, (dir, manifest, warnings) -> {
                manifest.put("upstream_version", "3.5.0");
                if (operation.equals("model-counts")) IsoquantModelCounts.run(options, dir, manifest, warnings);
                else IsoquantTpm.run(options, dir, manifest);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See isoquant --help.");
            return 2;
        }
    }
}
