/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.*;
import org.jlinalg.cli.UkbCollapseMeta.Binary;
import org.jlinalg.cli.UkbCollapseMeta.Quantitative;

/** R047 aggregate collapsing association meta-analysis, one sorted contrast at a time. */
public final class UkbCollapseMetaCli {
    private UkbCollapseMetaCli() {}

    private static final String HELP = """
            ukb-collapse-meta binary|quantitative --input strata.tsv[.gz] --out NEW
            ukb-collapse-meta carriers --samples FILE --variants FILE --genotypes FILE --out NEW
              --trait ID --type binary|quantitative --panel WES|WGS --ptv-revel require|exempt
              --rec-single exclude|noncarrier --unlisted reference|missing|error [--cautions FILE]
              [--individuals yes|no] [--transform within|supplied]
            For individual inputs see docs/literature/ukb-carriers.md. Keep all sample data private.
            For aggregate binary and quantitative modes follow these rules.
            Supply disjoint ancestry groups, up to five per trait, gene and mask.
            Use UTF-8 TSV sorted in ascending text order by trait, gene, mask.
            Begin with trait gene mask ancestry. Then use the fields for one mode.
            binary        case_carriers case_noncarriers control_carriers control_noncarriers
            quantitative  beta se
            Keep sequencing panels separate. Align the carrier contrast and trait scale first.
            Binary strata need at least five cases and one control. One eligible stratum
            uses Fisher or a Wald test. Multiple strata use exact conditional CMH or
            fixed inverse variance. Inspect pooled.tsv, decisions.tsv and WARNINGS.md.
            SKIP3. Restore the input. FAIL2. Check the specified row and retry in a new folder.
            See docs/literature/ukb-collapse-meta/README.md.
            """;
    private static final String KEYS = "trait\tgene\tmask\tancestry";
    private static final String COLUMNS = "trait\tgene\tmask\teligible\tinformative\tmethod\testimate\tlower"
            + "\tupper\tse\tstatistic\tp\tcorrected_statistic\tcorrected_p\tq\tq_p\ti_squared\tstatus"
            + "\tasymptotic_statistic\tasymptotic_p\tasymptotic_or\tlog10_p\trefined_or\trefined_lower\trefined_upper\n";
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static final Pattern COUNT = Pattern.compile("[0-9]+");
    private static final double NA = Double.NaN;

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            if (args[0].equals("carriers")) return UkbCarriers.run(args,output,error);
            boolean binary = args[0].equals("binary");
            if (!binary && !args[0].equals("quantitative"))
                throw new IllegalArgumentException("Select binary or quantitative");
            var opts = options(Arrays.copyOfRange(args, 1, args.length), Set.of("input", "out"));
            Path input = Path.of(required(opts, "input")).toAbsolutePath().normalize();
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "ukb-collapse-meta", (folder, manifest) -> {
                String status;
                Path results = Files.createDirectory(folder.resolve("results"));
                manifest.put("mode", args[0]);
                manifest.put("study", "R047");
                try {
                    if (!Files.isReadable(input) || !Files.isRegularFile(input))
                        throw new NoSuchFileException("Supply a readable stratum table at " + input);
                    String before = hash(input);
                    Counts counts = calculate(input, results, binary);
                    if (!before.equals(hash(input))) throw new IOException("Input changed during analysis");
                    manifest.put("input_sha256", Map.of("input", before));
                    manifest.put("strata", counts.rows);
                    manifest.put("groups", counts.groups);
                    manifest.put("no_result", counts.none);
                    manifest.put("excluded_strata", counts.excluded);
                    counts.warn(warnings);
                    status = counts.groups == counts.none ? "NO_RESULT" : "completed";
                } catch (Exception problem) {
                    boolean skip = problem instanceof NoSuchFileException && !Files.isReadable(input);
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore the input table." : "Check counts, scales, keys, order and file access.")
                            + " See ukb-collapse-meta --help. Retry in a new directory.");
                }
                if (code[0] == 0)
                    for (String name : List.of("pooled.tsv", "decisions.tsv"))
                        Files.move(results.resolve(name), folder.resolve(name));
                removeTree(results);
                manifest.put("analysis_status", status);
                Files.writeString(folder.resolve("WARNINGS.md"), "# UK Biobank collapsing analysis — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See ukb-collapse-meta --help and choose a new output directory.");
            return 2;
        }
    }

    private static final class Counts {
        long rows, groups, none, excluded, fixed, single, boundary, precision, tiny, refinedOnly;
        void warn(List<String> warnings) {
            if (none > 0) warnings.add("NO_RESULT. " + none + " groups have no informative eligible stratum. "
                    + "Check case totals and carrier margins in decisions.tsv.");
            if (excluded > 0) warnings.add("WARNING. " + excluded + " excluded strata. "
                    + "Check the five-case minimum and missing controls in decisions.tsv.");
            if (fixed > 0) warnings.add("WARNING. " + fixed + " eligible strata have constant carrier status. "
                    + "Inspect informative before interpreting a pooled result.");
            if (single > 0) warnings.add("WARNING. " + single + " single-stratum results. "
                    + "Use the method column to distinguish these from multi-ancestry tests.");
            if (boundary > 0) warnings.add("WARNING. " + boundary + " odds ratios are zero or infinite. "
                    + "Inspect the margins. A finite interval may be unavailable.");
            if (precision > 0) warnings.add("WARNING. " + precision + " exact fits differ by over 1% "
                    + "on at least one endpoint under tighter inversion. Compare refined_or and its limits.");
            if (refinedOnly > 0) warnings.add("WARNING. " + refinedOnly + " extreme tables exceeded the "
                    + "ordinary probability range. Only the refined fit is available. Check REFINED_ONLY rows.");
            if (tiny > 0) warnings.add("WARNING. " + tiny + " primary probabilities underflowed. "
                    + "Use log10_p when available. Do not interpret zero as an exact probability.");
        }
    }

    private static Counts calculate(Path input, Path dir, boolean binary) throws IOException {
        String expected = KEYS + (binary ? "\tcase_carriers\tcase_noncarriers\tcontrol_carriers\tcontrol_noncarriers"
                : "\tbeta\tse");
        Counts counts = new Counts();
        try (var in = textReader(input);
             var pooled = Files.newBufferedWriter(dir.resolve("pooled.tsv"));
             var decisions = Files.newBufferedWriter(dir.resolve("decisions.tsv"))) {
            if (!expected.equals(in.readLine())) throw new IOException("Expected tab-separated header " + expected);
            pooled.write(COLUMNS);
            decisions.write(KEYS + "\tline\tdecision\n");
            Group group = null;
            for (String line; (line = in.readLine()) != null;) {
                counts.rows++;
                try {
                    String[] fields = line.split("\t", -1);
                    if (fields.length != (binary ? 8 : 6)) throw new IllegalArgumentException("Wrong number of fields");
                    for (int i = 0; i < 4; i++) {
                        String s = fields[i];
                        if (s.isBlank() || !s.equals(s.strip()) || s.contains("\"") || s.contains("\uFFFD")
                                || s.chars().anyMatch(Character::isISOControl))
                            throw new IllegalArgumentException("Invalid identifier in field " + (i + 1));
                    }
                    String key = fields[0] + "\t" + fields[1] + "\t" + fields[2];
                    if (group == null || !key.equals(group.key)) {
                        if (group != null) {
                            if (key.compareTo(group.key) < 0)
                                throw new IllegalArgumentException("Sort ascending by trait, gene and mask");
                            group.finish(pooled, counts);
                        }
                        group = new Group(key);
                    }
                    String decision = group.add(fields, binary, counts);
                    decisions.write(key + "\t" + fields[3] + "\t" + (counts.rows + 1) + "\t" + decision + "\n");
                } catch (RuntimeException e) {
                    throw new IOException("Line " + (counts.rows + 1) + ". " + e.getMessage(), e);
                }
            }
            if (group == null) throw new IOException("No data rows. Supply at least one stratum");
            group.finish(pooled, counts);
        }
        return counts;
    }

    private static final class Group {
        final String key;
        final Set<String> ancestries = new HashSet<>();
        final List<Binary> tables = new ArrayList<>();
        final List<Quantitative> effects = new ArrayList<>();
        int informative;

        Group(String key) { this.key = key; }

        String add(String[] row, boolean binary, Counts counts) {
            if (!ancestries.add(row[3].toUpperCase(Locale.ROOT)))
                throw new IllegalArgumentException("Duplicate ancestry in " + key);
            if (ancestries.size() > 5) throw new IllegalArgumentException("At most five ancestry strata per group");
            if (!binary) {
                effects.add(new Quantitative(number(row[4]), number(row[5])));
                informative++;
                return "INCLUDED";
            }
            long a = count(row[4]), b = count(row[5]), c = count(row[6]), d = count(row[7]);
            if (a + b + c + d > Integer.MAX_VALUE)
                throw new IllegalArgumentException("Stratum total exceeds 2147483647");
            if (a + b < 5 || c + d == 0) {
                counts.excluded++;
                return a + b < 5 ? "FEWER_THAN_FIVE_CASES" : "NO_CONTROLS";
            }
            tables.add(new Binary(a, b, c, d));
            if (a + c == 0 || b + d == 0) {
                counts.fixed++;
                return "CONSTANT_MARGIN";
            }
            informative++;
            return "INCLUDED";
        }

        void finish(Writer out, Counts counts) throws IOException {
            counts.groups++;
            int k = tables.size() + effects.size();
            out.write(key + "\t" + k + "\t" + informative + "\t");
            if (informative == 0) {
                counts.none++;
                out.write("NA" + "\tNA".repeat(11) + "\tNO_RESULT" + "\tNA".repeat(7) + "\n");
                return;
            }
            try {
                var result = effects.isEmpty() ? UkbCollapseMeta.binary(tables) : UkbCollapseMeta.quantitative(effects);
                if (k == 1) counts.single++;
                boolean exact = tables.size() > 1;
                var cmh = exact ? UkbExactCmh.test(tables) : null;
                var fit = exact ? cmh.publishedScale() : null;
                var refined = exact ? cmh.refined() : null;
                boolean sensitive = exact && (different(fit.odds(), refined.odds())
                        || different(fit.lower(), refined.lower()) || different(fit.upper(), refined.upper()));
                if (sensitive) counts.precision++;
                double estimate = exact ? fit.odds() : result.estimate();
                double p = exact ? cmh.p() : result.p();
                if (!(p >= 0 && p <= 1)) throw new ArithmeticException("Invalid probability");
                if (p == 0) counts.tiny++;
                boolean boundary = !tables.isEmpty() && (estimate == 0 || Double.isInfinite(estimate));
                if (boundary) counts.boundary++;
                if (exact && cmh.refinedOnly()) counts.refinedOnly++;
                String status = exact && cmh.refinedOnly() ? "REFINED_ONLY" : boundary ? "BOUNDARY" : sensitive ? "CHECK_PRECISION" : "OK";
                row(out, new String[]{exact ? "EXACT_CMH" : result.method(), fmt(estimate),
                        fmt(exact ? fit.lower() : result.lower()), fmt(exact ? fit.upper() : result.upper()),
                        fmt(exact ? NA : result.se()), fmt(exact ? NA : result.statistic()), fmt(p),
                        fmt(result.adjustedStatistic()), fmt(result.adjustedP()), fmt(result.q()),
                        fmt(result.qP()), fmt(result.iSquared()), status, fmt(exact ? result.statistic() : NA),
                        fmt(exact ? result.p() : NA), fmt(exact ? result.estimate() : NA),
                        fmt(exact ? cmh.log10P() : p > 0 ? Math.log10(p) : NA),
                        fmt(exact ? refined.odds() : NA), fmt(exact ? refined.lower() : NA),
                        fmt(exact ? refined.upper() : NA)});
            } catch (RuntimeException problem) {
                throw new IOException("Group " + key + ". " + problem.getMessage(), problem);
            }
        }
    }

    private static boolean different(double a, double b) {
        return a != b && Math.abs(a - b) > 0.01 * Math.abs(b);
    }

    private static String fmt(double value) {
        if (Double.isNaN(value)) return "NA";
        if (Double.isInfinite(value)) return value < 0 ? "-Inf" : "Inf";
        return Double.toString(value);
    }

    private static long count(String field) {
        if (!COUNT.matcher(field).matches()) throw new IllegalArgumentException("Expected a nonnegative integer count");
        return Integer.parseInt(field);
    }

    private static double number(String field) {
        if (!DECIMAL.matcher(field).matches()) throw new IllegalArgumentException("Expected a decimal beta or SE");
        double x = Double.parseDouble(field);
        if (!Double.isFinite(x) || (x == 0 && new java.math.BigDecimal(field).signum() != 0))
            throw new IllegalArgumentException("Unrepresentable beta or SE");
        return x;
    }
}
