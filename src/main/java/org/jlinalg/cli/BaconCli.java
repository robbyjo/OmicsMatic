/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import jdistlib.Normal;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class BaconCli {
    private BaconCli() {}
    private static final String HELP = """
            bacon --input STATS.tsv --out NEW [--format tsv|p173] [--exclude-na true|false]
              [--threshold 3.6e-8] [--seed 1 --iterations 5000 --burnin 2000
              --bins 1000|none --trim 0.999 --level 0.05 | --bias B --inflation I]
              Supply one TSV with columns id b se or id z. The p173 CSV uses Probe b se.
              Inputs may be gzip-compressed. Explicit NA exclusion preserves rows with NA results.
              Fit a three-component empirical null using bacon 1.18.0 defaults, or supply both
              fixed parameters for replay. Only binned fitting trims tails. Check fit.tsv,
              trace.tsv (fitted mode), adjusted.tsv and WARNINGS.md. See docs/literature/ewas.md.
              SKIP3 missing file or unestimable fit. FAIL2 invalid options or data.
            """;
    private static final Set<String> FIT_OPTIONS = Set.of("seed", "iterations", "burnin", "bins", "trim", "level");
    private record Datum(String id, double z, double b, double se) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = new HashSet<>(FIT_OPTIONS);
            Collections.addAll(allowed, "input", "out", "format", "threshold", "exclude-na", "bias", "inflation");
            var opts = options(args, allowed);
            return VariantScoreAnalysis.execute("bacon", "adjust", opts, out, err,
                    (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bacon --help.");
            return 2;
        }
    }

    private static BaconModel.Settings settings(Map<String,String> opts) throws IOException {
        int iterations = positive(opts.getOrDefault("iterations", "5000"), "iterations");
        int burnin = positive(opts.getOrDefault("burnin", "2000"), "burnin");
        String count = opts.getOrDefault("bins", "1000");
        int bins = "none".equals(count) ? 0 : positive(count, "bins");
        double trim = number(opts.getOrDefault("trim", "0.999"), "trim");
        double level = number(opts.getOrDefault("level", "0.05"), "level");
        int seed;
        try {
            seed = Integer.parseInt(opts.getOrDefault("seed", "1"));
            if (seed == Integer.MIN_VALUE) throw new NumberFormatException();
        } catch (NumberFormatException ex) {
            throw new IOException("Supply --seed as a signed R integer from -2147483647 to 2147483647");
        }
        if (burnin >= iterations || bins > 1_000_000 || trim <= .5 || trim > 1 || level <= 0 || level >= 1)
            throw new IOException("Use 0 < burnin < iterations, at most 1000000 bins, .5 < trim <= 1 and 0 < level < 1");
        return new BaconModel.Settings(seed, iterations, burnin, bins, trim, level);
    }

    private static double statistic(CSVRecord row, String name, boolean exclude) throws IOException {
        String value = field(row, name);
        if ("NA".equals(value)) {
            if (exclude) return Double.NaN;
            throw new IOException("NA at row " + row.getRecordNumber() + ". Review missingness or set --exclude-na true");
        }
        return number(value, name + " at row " + row.getRecordNumber());
    }

    private static List<Datum> read(Path file, boolean study, boolean exclude) throws IOException {
        var rows = new ArrayList<Datum>();
        var ids = new HashSet<String>();
        String key = study ? "Probe" : "id";
        CSVFormat format = (study ? CSVFormat.DEFAULT : CSVFormat.TDF).builder().setHeader()
                .setSkipHeaderRecord(true).setAllowMissingColumnNames(study).get();
        try (var in = FollowupSupport.textReader(file); var parser = format.parse(in)) {
            var header = parser.getHeaderNames();
            // Only the optional leading R write.csv row index may be unnamed.
            var names = study && !header.isEmpty() && header.get(0).isEmpty() ? header.subList(1, header.size()) : header;
            boolean effects = names.contains("b") && names.contains("se");
            if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size()
                    || (study ? !effects || !names.contains(key)
                    : !names.equals(List.of(key, "b", "se")) && !names.equals(List.of(key, "z"))))
                throw new IOException("Use TSV with id b se or id z, or --format p173 CSV with Probe b se");
            for (var row : parser) {
                String id = field(row, key);
                if (!id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl) || !ids.add(id))
                    throw new IOException("Supply unique clean identifiers. Check row " + row.getRecordNumber());
                double b = effects ? statistic(row, "b", exclude) : Double.NaN;
                double se = effects ? statistic(row, "se", exclude) : Double.NaN;
                if (se <= 0) throw new IOException("Expected positive se at row " + row.getRecordNumber());
                double z = effects ? b / se : statistic(row, "z", exclude);
                if (Double.isInfinite(z)) throw new IOException("Statistic overflow at row " + row.getRecordNumber());
                rows.add(new Datum(id, z, b, se));
            }
        }
        return rows;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        boolean fixed = opts.containsKey("bias") || opts.containsKey("inflation");
        if (fixed && (!opts.containsKey("bias") || !opts.containsKey("inflation")
                || !Collections.disjoint(FIT_OPTIONS, opts.keySet())))
            throw new IOException("For replay supply both --bias and --inflation and omit fitting options");
        double threshold = number(opts.getOrDefault("threshold", "3.6e-8"), "threshold");
        if (threshold <= 0 || threshold > 1) throw new IOException("Use 0 < threshold <= 1");
        boolean study = switch (opts.getOrDefault("format", "tsv")) {
            case "p173" -> true;
            case "tsv" -> false;
            default -> throw new IOException("Use --format tsv or p173");
        };
        boolean exclude = switch (opts.getOrDefault("exclude-na", "false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use --exclude-na true or false");
        };
        if (!opts.containsKey("input")) throw new VariantScoreAnalysis.Unavailable("Supply --input. See bacon --help");
        var pin = input(opts, "input");
        var rows = read(pin.path(), study, exclude);
        double[] z = rows.stream().mapToDouble(Datum::z).filter(Double::isFinite).toArray();
        if (z.length == 0) throw new VariantScoreAnalysis.Unavailable("Supply at least one complete statistic");
        if (z.length < rows.size()) warnings.add("WARNING. " + (rows.size() - z.length)
                + " incomplete rows retained as NA. Review the missing statistics in the input.");
        meta.put("input_sha256", pin.sha256());
        meta.put("threshold", threshold);
        meta.put("bacon_version_profile", "1.18.0");
        BaconModel.Fit fit;
        if (fixed) {
            fit = new BaconModel.Fit(number(opts.get("bias"), "bias"), number(opts.get("inflation"), "inflation"));
            if (fit.inflation() <= 0) throw new IOException("Use a positive --inflation");
            warnings.add("WARNING. Fixed replay uses supplied parameters. Verify their source before interpreting results.");
        } else {
            var s = settings(opts);
            meta.put("settings", Map.of("seed", s.seed(), "iterations", s.iterations(), "burnin", s.burnin(),
                    "bins", s.bins(), "trim", s.trim(), "level", s.level()));
            if (s.bins() == 0 && opts.containsKey("trim"))
                warnings.add("WARNING. Unbinned fits use all complete rows. Omit --trim or request bins.");
            warnings.add("WARNING. New stochastic fit. Check trace.tsv for mixing and repeat with other seeds."
                    + (study ? " The P173 script did not specify its seed." : ""));
            fit = new BaconModel(z, s).estimate(dir);
        }
        int hits = adjust(dir, rows, fit, threshold);
        try (var summary = output(dir, "fit.tsv", "mode", "bias", "inflation", "n", "used", "significant")) {
            summary.printRecord(fixed ? "fixed" : "estimated", fit.bias(), fit.inflation(), rows.size(), z.length, hits);
        }
        pin.check();
    }

    private static int adjust(Path dir, List<Datum> rows, BaconModel.Fit fit, double threshold) throws IOException {
        int hits = 0;
        try (var table = output(dir, "adjusted.tsv", "id", "z", "z_INF", "beta_INF", "se_INF", "P_INF", "significant")) {
            for (var r : rows) {
                if (Double.isNaN(r.z)) {
                    table.printRecord(r.id, "NA", "NA", "NA", "NA", "NA", "NA");
                    continue;
                }
                double z = (r.z - fit.bias()) / fit.inflation();
                double beta = r.b - r.se * fit.bias(), se = r.se * fit.inflation();
                boolean effects = !Double.isNaN(r.se);
                if (!Double.isFinite(z) || (effects && (!Double.isFinite(beta) || !Double.isFinite(se) || se <= 0)))
                    throw new IOException("Correction exceeds numeric range. Check statistics and fit for " + r.id);
                double p = 2 * Normal.cumulative(-Math.abs(z), 0, 1, true, false);
                boolean hit = p < threshold;
                if (hit) hits++;
                table.printRecord(r.id, r.z, z, effects ? Double.toString(beta) : "NA",
                        effects ? Double.toString(se) : "NA", p, hit);
            }
        }
        return hits;
    }
}
