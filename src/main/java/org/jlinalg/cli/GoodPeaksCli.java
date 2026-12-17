/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** P163 descriptive comparisons on numeric inputs supplied before and after consensus formation. */
final class GoodPeaksCli {
    private GoodPeaksCli() {}

    private record Thresholds(double score, double fold, double summit) {
        static Thresholds forProfile(String name) throws IOException {
            return switch (name) {
                case "p163" -> new Thresholds(7.5, 4, 3);
                case "script-default" -> new Thresholds(50, 3, 5);
                case "alternate" -> new Thresholds(7.5, 4, 2.5);
                case "chip-note" -> new Thresholds(50, 3, 15);
                default -> throw new IOException("Use --profile p163, script-default, alternate or chip-note");
            };
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                good-peaks screen --input scores.tsv --profile p163 --out NEW
                  Before consensus. Columns id score.
                good-peaks compare --input totals.tsv --profile p163 --out NEW
                  Already screened and pooled. Columns id VEH_sum DB_sum VEH_max DB_max.
                good-peaks summarize --input labels.tsv --out NEW
                  Previously assigned categories. Columns id Change.
                Use TSV. Profiles p163, script-default, alternate, chip-note.
                Descriptive only. No significance tests. Inspect WARNINGS.md.
                SKIP3 restore files. FAIL2 check headers, data and flags. See docs/literature/good-peaks.md.""");
            return 0;
        }
        try {
            String operation = args[0];
            var allowed = switch (operation) {
                case "screen", "compare" -> Set.of("input", "profile", "out");
                case "summarize" -> Set.of("input", "out");
                default -> throw new IOException("Choose screen, compare or summarize");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return execute("good-peaks", operation, opts, out, err, (dir, manifest, warnings) -> {
                String profile = operation.equals("summarize") ? null : FollowupSupport.required(opts, "profile");
                Thresholds limits = profile == null ? null : Thresholds.forProfile(profile);
                var source = input(opts, "input");
                if (limits != null) {
                    manifest.put("profile", profile);
                    manifest.put("min_score", limits.score);
                    manifest.put("min_summit", limits.summit);
                    manifest.put("fold_cutoff", limits.fold);
                    if (!profile.equals("p163"))
                        warnings.add("The selected " + profile + " thresholds differ from the article's main criteria. Check the profile.");
                }
                if (operation.equals("screen")) {
                    screen(source.path(), dir, limits, manifest, warnings);
                } else {
                    Counts counts = operation.equals("compare")
                            ? compare(source.path(), dir, limits, warnings)
                            : summarize(source.path(), warnings);
                    counts.write(dir, manifest, warnings);
                }
                source.check();
                manifest.put("input_sha256", source.sha256());
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See good-peaks --help.");
            return 2;
        }
    }

    private static String key(CSVRecord row, Set<String> seen) throws IOException {
        String name = field(row, "id");
        if (name.equals("NA") || !name.equals(name.strip()) || name.chars().anyMatch(Character::isISOControl)
                || !seen.add(name))
            throw new IOException("Use unique nonmissing single-line IDs. Check row " + row.getRecordNumber());
        return name;
    }

    private static double value(CSVRecord row, String key) throws IOException {
        double x = number(field(row, key), key + " on row " + row.getRecordNumber());
        if (x < 0 && !key.equals("score"))
            throw new IOException("Expected nonnegative " + key + " on row " + row.getRecordNumber());
        return x;
    }

    private static void screen(Path input, Path dir, Thresholds limits, Map<String,Object> manifest,
                               List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        int passed = 0;
        try (var rows = open(input, "id", "score");
             var out = output(dir, "scores.tsv", "id", "score", "decision")) {
            for (CSVRecord row : rows) {
                String id = key(row, seen);
                double score = value(row, "score");
                boolean keep = score > limits.score;
                if (keep) passed++;
                out.printRecord(id, score, keep ? "keep" : "exclude");
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply at least one original score");
        manifest.put("rows", seen.size());
        manifest.put("kept", passed);
        warnings.add("First filter only. Use summaries prepared from passing rows under the same profile for compare.");
        if (passed == 0) warnings.add("No score passed. Check scale and profile before proceeding.");
    }

    // Split the exponent and mantissa near powers of two to preserve exact fourfold boundaries.
    private static double log2(double x) {
        int exponent = Math.getExponent(x);
        double fraction = Math.scalb(x, -exponent);
        if (fraction > Math.sqrt(2)) {
            fraction /= 2;
            exponent++;
        }
        return exponent + Math.log(fraction) / Math.log(2);
    }

    private static Counts compare(Path input, Path dir, Thresholds limits, List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        Counts counts = new Counts();
        double threshold = log2(limits.fold);
        try (var rows = open(input, "id", "VEH_sum", "DB_sum", "VEH_max", "DB_max");
             var audit = output(dir, "summits.tsv", "id", "summit", "decision");
             var out = output(dir, "changes.tsv", "id", "VEH_sum", "DB_sum", "VEH_max", "DB_max",
                     "ratio", "Log2FC", "Change")) {
            for (CSVRecord row : rows) {
                String id = key(row, seen);
                double reference = value(row, "VEH_sum"), comparison = value(row, "DB_sum");
                double refMax = value(row, "VEH_max"), cmpMax = value(row, "DB_max");
                double summit = Math.max(refMax, cmpMax);
                if (summit <= limits.summit) {
                    audit.printRecord(id, summit, "exclude");
                    counts.excluded++;
                    continue;
                }
                audit.printRecord(id, summit, "keep");
                double ratio = Math.max(1, comparison) / Math.max(1, reference);
                double log = log2(ratio);
                String label = log > threshold ? "Gained" : log < -threshold ? "Lost" : "Unchanged";
                counts.record(label);
                out.printRecord(id, reference, comparison, refMax, cmpMax, ratio, log, label);
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply at least one screened summary");
        warnings.add("Check that summaries were prepared after the original score filter for this profile. "
                + "The comparison is descriptive. No p-values, FDR or replicate inference.");
        return counts;
    }

    private static Counts summarize(Path input, List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        Counts counts = new Counts();
        try (var rows = open(input, "id", "Change")) {
            for (CSVRecord row : rows) {
                key(row, seen);
                counts.record(field(row, "Change"));
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply at least one previously assigned label");
        warnings.add("Previously assigned labels only. Neither thresholds nor input intensities were verified.");
        return counts;
    }

    private static final class Counts {
        int gained, lost, unchanged, excluded;

        void record(String label) throws IOException {
            switch (label) {
                case "Gained" -> gained++;
                case "Lost" -> lost++;
                case "Unchanged" -> unchanged++;
                default -> throw new IOException("Expected Change to be Gained, Lost or Unchanged");
            }
        }

        void write(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
            int n = gained + lost + unchanged;
            manifest.put("rows", n + excluded);
            manifest.put("classified", n);
            manifest.put("excluded", excluded);
            if (n == 0) warnings.add("No summary passed the summit threshold. Fractions are undefined. Check units and profile.");
            try (var out = output(dir, "summary.tsv", "Change", "count", "classified", "fraction")) {
                out.printRecord("Gained", gained, n, n == 0 ? "NA" : (double) gained / n);
                out.printRecord("Lost", lost, n, n == 0 ? "NA" : (double) lost / n);
                out.printRecord("Unchanged", unchanged, n, n == 0 ? "NA" : (double) unchanged / n);
            }
        }
    }
}
