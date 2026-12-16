/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.Set;

/** Extract unambiguous isolated substitutions on the reference strand of a pairwise crop alignment. */
final class TasselMafSnps {
    static final String HELP = """
        tassel maf-snps --maf pairwise.maf[.gz] --out NEW
        Write snps.tsv with 1-based reference coordinates for A/C/G/T substitutions flanked on
        both sides by an aligned canonical match in the same block. Read pairwise UCSC MAF
        with the forward reference first. Retain the query name and strand as written.
        summary.tsv counts matching, mismatching, gapped and ambiguous columns. Indels,
        adjacent substitutions and block-end substitutions require the original conversion.
        Output rows follow input block order, including overlapping blocks.
        """;

    private TasselMafSnps() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("maf", "out"));
            return VariantScoreAnalysis.execute("tassel", "maf-snps", options, out, err, (work, manifest, warnings) -> {
                String input = options.get("maf");
                if (input == null || input.isBlank()) throw new IllegalArgumentException("Supply --maf FILE");
                Path path = Path.of(input).toAbsolutePath().normalize();
                var before = Files.readAttributes(path, BasicFileAttributes.class);
                var counts = read(path, work);
                String checksum = FollowupSupport.hash(path);
                var after = Files.readAttributes(path, BasicFileAttributes.class);
                if (before.size() != after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                        || !java.util.Objects.equals(before.fileKey(), after.fileKey()))
                    throw new IOException("MAF changed during analysis. Finish writing the input before retrying");
                manifest.put("maf_sha256", checksum);
                manifest.put("alignment_blocks", counts.blocks);
                manifest.put("isolated_snp_rows", counts.reported);
                if (counts.reported == 0)
                    warnings.add("No isolated canonical SNP met the two-flanking-matches rule. Inspect summary.tsv for the observed columns.");
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage());
            return 2;
        }
    }

    private static final class Counts {
        long blocks, reverseQuery, columns, gaps, ambiguous, matches, mismatches, reported;
    }

    private static boolean canonical(char base) {
        return base == 'A' || base == 'C' || base == 'G' || base == 'T';
    }

    private static boolean matchingAt(String ref, String query, int i) {
        return i >= 0 && i < ref.length() && canonical(ref.charAt(i)) && ref.charAt(i) == query.charAt(i);
    }

    private static void callBlock(TasselMaf.Block block, Counts counts, VariantScoreAnalysis.TableWriter snps) throws IOException {
        var ref = block.reference();
        var query = block.query();
        if (!ref.strand().equals("+"))
            throw new IOException("MAF block at line " + block.line() + " requires a forward reference for maf-snps");
        String a = ref.sequence(), b = query.sequence();
        counts.blocks++;
        if (query.strand().equals("-")) counts.reverseQuery++;
        long position = ref.start();
        for (int i = 0; i < a.length(); i++) {
            char r = a.charAt(i), q = b.charAt(i);
            counts.columns++;
            if (r != '-') position++;
            if (r == '-' || q == '-') {
                counts.gaps++;
            } else if (!canonical(r) || !canonical(q)) {
                counts.ambiguous++;
            } else if (r == q) {
                counts.matches++;
            } else {
                counts.mismatches++;
                if (matchingAt(a, b, i-1) && matchingAt(a, b, i+1)) {
                    snps.printRecord(counts.blocks, ref.source(), position, r, q, query.source(), query.strand());
                    counts.reported++;
                }
            }
        }
    }

    private static Counts read(Path path, Path work) throws IOException {
        Counts counts = new Counts();
        try (var snps = VariantScoreAnalysis.output(work, "snps.tsv", "block", "reference", "position_1based",
                     "ref", "alt", "query", "query_strand")) {
            TasselMaf.read(path, block -> callBlock(block, counts, snps));
        }
        try (var summary = VariantScoreAnalysis.output(work, "summary.tsv", "blocks", "reverse_query_blocks",
                    "aligned_columns", "gap_columns", "ambiguous_columns", "canonical_matches", "canonical_mismatches",
                    "isolated_snps", "mismatches_outside_isolated_scope")) {
            summary.printRecord(counts.blocks, counts.reverseQuery, counts.columns, counts.gaps, counts.ambiguous,
                    counts.matches, counts.mismatches, counts.reported, counts.mismatches-counts.reported);
        }
        return counts;
    }
}
