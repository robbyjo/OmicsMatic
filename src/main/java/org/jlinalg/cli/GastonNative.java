/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;
import jdistlib.Beta;

import static org.jlinalg.cli.FollowupSupport.*;

/** GWAS QQ coordinates corresponding to gaston 1.6 qqplot.pvalues. */
final class GastonNative {
    static final String HELP = """
            gaston qq --input TABLE.tsv[.gz] --out NEW [--p-column p]
                      [--thinning true|false] [--confidence-level 0.95]
            Positive p-values determine ranks. Missing and zero p-values are counted and omitted.
            points.tsv contains the displayed ranks, band.tsv the 200 pointwise beta bounds,
            and qq.svg the graph. For constant observations, use --thinning false.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "p-column", "confidence-level", "thinning"));
            Path input = Path.of(required(opts, "input"));
            double level = number(opts, "confidence-level", .95);
            if (!(level > 0 && level < 1) || .5 + level / 2 == 1 || .5 - level / 2 == 0)
                throw new IllegalArgumentException("Choose a confidence level strictly between 0 and 1 with finite beta bounds");
            boolean thin = bool(opts, "thinning", true);
            String column = opts.getOrDefault("p-column", "p");
            transaction(opts, "gaston-qq", (dir, manifest) -> {
                Data data = read(input, column);
                if (data.zeros > 0) err.println("Warning: omitted " + data.zeros + " zero p-values as in gaston.");
                if (data.n == 0) throw new NoPlot("No positive finite p-values after excluding " + data.zeros
                        + " zero and " + data.missing + " missing values. Check the selected column.");
                Arrays.sort(data.values, 0, data.n);
                if (thin && data.n > 1 && logP(data.values[0]) == logP(data.values[data.n - 1]))
                    throw new NoPlot("Constant observed coordinates make the gaston thinning grid undefined. Rerun with --thinning false.");
                int shown = write(dir, data, thin, level);
                manifest.put("input_sha256", hash(input));
                manifest.put("p_column", column);
                manifest.put("total_rows", (long) data.n + data.zeros + data.missing);
                manifest.put("missing", data.missing);
                manifest.put("zeros", data.zeros);
                manifest.put("positive", data.n);
                manifest.put("displayed", shown);
                manifest.put("thinning", thin);
                manifest.put("confidence_level", level);
                if (data.zeros + data.missing > 0)
                    Files.writeString(dir.resolve("WARNINGS.md"), "Omitted " + data.zeros + " zero and " + data.missing
                            + " missing p-values before calculating the ranks and confidence band.\n");
            });
            out.println("Wrote QQ points, confidence band and SVG to " + opts.get("out"));
            return 0;
        } catch (NoSuchFileException | NoPlot skip) {
            err.println("SKIP3. " + skip.getMessage());
            return 3;
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage());
            return 2;
        }
    }

    private static final class NoPlot extends IOException {
        private static final long serialVersionUID = 1L;
        NoPlot(String message) { super(message); }
    }

    private static final class Data {
        double[] values = new double[4096];
        int n;
        long missing, zeros;
        void add(double value) {
            if (n == values.length) values = Arrays.copyOf(values, Math.addExact(n, n / 2));
            values[n++] = value;
        }
    }

    private static Data read(Path path, String column) throws IOException {
        Data data = new Data();
        try (BufferedReader reader = textReader(path)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Missing TSV header");
            String[] header = line.split("\t", -1);
            int index = -1;
            for (int i = 0; i < header.length; i++) {
                if (header[i].equals(column)) {
                    if (index >= 0) throw new IOException("Ambiguous p-value column: " + column);
                    index = i;
                }
            }
            if (index < 0) throw new IOException("No p-value column '" + column + "'; set --p-column");
            long row = 1;
            while ((line = reader.readLine()) != null) {
                row++;
                int start = 0, end = -1, fields = 1, pos = -1;
                while ((pos = line.indexOf('\t', pos + 1)) >= 0) {
                    if (fields == index) start = pos + 1;
                    if (fields == index + 1) end = pos;
                    fields++;
                }
                if (fields != header.length) throw new IOException("Unexpected TSV width on row " + row);
                String raw = line.substring(start, end < 0 ? line.length() : end).trim();
                if (raw.isEmpty() || raw.equals("NA") || raw.equals("NaN")) {
                    data.missing++;
                    continue;
                }
                double p;
                try { p = Double.parseDouble(raw); }
                catch (NumberFormatException e) { throw new IOException("Invalid p-value on row " + row + ": " + raw); }
                if (!(p >= 0 && p <= 1)) throw new IOException("p-value outside [0,1] on row " + row + ": " + raw);
                if (p == 0) data.zeros++;
                else data.add(p);
            }
        }
        return data;
    }

    private static double logP(double p) { return p == 1 ? 0 : -Math.log10(p); }

    private static double expected(double rank, int n) { return logP(rank / (n + 1.0)); }

    static double[][] band(int n, double level) {
        double[][] band = new double[200][3];
        double logN = Math.log10(n);
        for (int i = 0; i < band.length; i++) {
            double k = i == 199 ? n : n * Math.pow(10, -logN + i * (logN / 199));
            double b = n + 1.0 - k;
            band[i][0] = expected(k, n);
            band[i][1] = logP(Beta.quantile(.5 + level / 2, k, b, true, false));
            band[i][2] = logP(Beta.quantile(.5 - level / 2, k, b, true, false));
        }
        return band;
    }

    private static int write(Path dir, Data data, boolean thin, double level) throws IOException {
        int n = data.n;
        double xMin = expected(n, n), xMax = expected(1, n);
        double yMin = logP(data.values[n - 1]), yMax = logP(data.values[0]);
        double dx = (xMax - xMin) / 10000, dy = (yMax - yMin) / 10000;
        double[] lastX = new double[10001];
        Arrays.fill(lastX, Double.NEGATIVE_INFINITY);
        double[][] band = band(n, level);
        try (BufferedWriter writer = Files.newBufferedWriter(dir.resolve("band.tsv"))) {
            writer.write("expected_neg_log10_p\tlower_neg_log10_p\tupper_neg_log10_p\n");
            for (double[] row : band) writer.write(row[0] + "\t" + row[1] + "\t" + row[2] + "\n");
        }
        int shown = 0;
        try (BufferedWriter table = Files.newBufferedWriter(dir.resolve("points.tsv"));
             BufferedWriter graph = Files.newBufferedWriter(dir.resolve("qq.svg"))) {
            var svg = new GastonQqSvg(graph, xMin, xMax, yMin, yMax);
            svg.begin(band, Math.log10(n));
            table.write("expected_neg_log10_p\tobserved_neg_log10_p\n");
            for (int i = n - 1; i >= 0; i--) {
                double x = expected(i + 1, n), y = logP(data.values[i]);
                if (thin && n > 1) {
                    int cell = (int) ((y - yMin) / dy);
                    if (x - lastX[cell] <= dx) continue;
                    lastX[cell] = x;
                }
                table.write(x + "\t" + y + "\n");
                svg.point(x, y);
                shown++;
            }
            svg.end();
        }
        return shown;
    }
}
