/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.stats.NumpyPolyfit;

final class NumpyCli {
    private static final String HELP = """
            numpy polyfit --input points.tsv[.gz] --out NEW [--reference-version 1.21.6|1.22.4|1.24.4] [--python EXE]
            Fit an unweighted degree-one polynomial with NumPy's default float64 rank cutoff.
            Native Java is the default. Supply --python to run the selected original NumPy release.
            Input columns (tab-separated): series, x, y. Rows sharing a series form one fit.
            fits.tsv reports slope, intercept, scaled-design rank, singular values, cutoff and residual sum of squares.
            An unavailable residual or second singular value is an empty field. Look in WARNINGS.md for rank warnings.
            """;
    private static final Set<String> VERSIONS = Set.of("1.21.6", "1.22.4", "1.24.4");

    private NumpyCli() {}
    private record Point(double x, double y) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            if (args.length == 0 || !"gene-ld".equals(args[0])) out.print(HELP);
            if (args.length == 0 || !"polyfit".equals(args[0])) out.print(NumpyGeneLdCli.HELP);
            return 0;
        }
        if (args[0].equals("gene-ld")) return NumpyGeneLdCli.run(args,out,err);
        if (!args[0].equals("polyfit")) {
            err.println("FAIL2. Choose numpy polyfit or gene-ld. See numpy --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "reference-version", "python"));
            return VariantScoreAnalysis.execute("numpy", "polyfit", options, out, err,
                    (dir, manifest, warnings) -> polyfit(options, dir, manifest, warnings));
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See numpy polyfit --help.");
            return 2;
        }
    }

    private static void polyfit(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException, InterruptedException {
        String version = options.getOrDefault("reference-version", "1.24.4");
        if (!VERSIONS.contains(version)) throw new IOException("Choose reference version 1.21.6, 1.22.4 or 1.24.4");
        Path input = Path.of(FollowupSupport.required(options, "input"));
        manifest.put("reference_numpy", version);
        manifest.put("degree", 1);
        manifest.put("rcond", "n * float64 epsilon");
        manifest.put("engine", options.containsKey("python") ? "original-numpy" : "native-java");
        manifest.put("input_sha256", FollowupSupport.hash(input));
        if (options.containsKey("python")) {
            NumpyOriginal.run(options.get("python"), version, input, dir, manifest, warnings);
            return;
        }
        var groups = new LinkedHashMap<String,List<Point>>();
        try (var reader = FollowupSupport.textReader(input)) {
            if (!"series\tx\ty".equals(reader.readLine())) throw new IOException("Expected tab-separated header series, x, y");
            String line;
            int record = 1;
            while ((line = reader.readLine()) != null) {
                record++;
                String[] fields = line.split("\t", -1);
                if (fields.length != 3 || fields[0].isBlank()) throw new IOException("Invalid series or field count at line " + record);
                try {
                    groups.computeIfAbsent(fields[0], key -> new ArrayList<>())
                            .add(new Point(number(fields[1]), number(fields[2])));
                } catch (NumberFormatException e) {
                    throw new IOException("Invalid number in series " + fields[0] + " at line " + record, e);
                }
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one row of observations");
        try (var writer = VariantScoreAnalysis.output(dir, "fits.tsv", "series", "n", "slope", "intercept", "rank",
                "singular_1", "singular_2", "rcond", "residual_ss")) {
            for (var entry : groups.entrySet()) {
                var points = entry.getValue();
                double[] x = new double[points.size()];
                double[] y = new double[points.size()];
                for (int i = 0; i < points.size(); i++) {
                    x[i] = points.get(i).x();
                    y[i] = points.get(i).y();
                }
                NumpyPolyfit.Fit fit;
                try {
                    fit = NumpyPolyfit.fit(x, y);
                } catch (IllegalArgumentException e) {
                    throw new IOException("Series " + entry.getKey() + ": " + e.getMessage(), e);
                }
                if (fit.rank() < 2) warnings.add("RankWarning for " + entry.getKey()
                        + ". The scaled design is rank deficient. Inspect the range of x before interpreting its slope.");
                if (fit.rank() == 2 && fit.singularValues()[1] <= Math.sqrt(Math.ulp(1.0)) * fit.singularValues()[0]) {
                    warnings.add("Ill-conditioned fit for " + entry.getKey() + ". Inspect the predictor range and units. "
                            + "To compare coefficients with the original NumPy release, supply --python.");
                }
                if (!Double.isFinite(fit.slope()) || !Double.isFinite(fit.intercept())) {
                    warnings.add("Nonfinite coefficients for " + entry.getKey() + ". Inspect nonfinite y and input scales.");
                }
                writer.printRecord(entry.getKey(), x.length, fit.slope(), fit.intercept(), fit.rank(), fit.singularValues()[0],
                        fit.singularValues().length > 1 ? fit.singularValues()[1] : "", fit.rcond(),
                        fit.residualSumSquares() == null ? "" : fit.residualSumSquares());
            }
        }
        manifest.put("series_count", groups.size());
    }

    private static double number(String field) {
        return switch (field.trim().toLowerCase(java.util.Locale.ROOT)) {
            case "nan" -> Double.NaN;
            case "inf", "+inf", "infinity", "+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(field);
        };
    }
}
