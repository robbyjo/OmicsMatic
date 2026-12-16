/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.FollowupSupport.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Named-matrix entry points for the PCoA and spatial Moran procedures in ape. */
final class ApeNative {
    static final String HELP = """
            ape pcoa --distance DIST.tsv[.gz] --out NEW [--correction none|lingoes|cailliez]
            ape moran --values VALUES.tsv[.gz] --weights WEIGHTS.tsv[.gz] --out NEW
                      [--scaled true|false] [--na-rm true|false] [--alternative two.sided|less|greater]
            Square matrices start with id followed by the observation IDs. Both axes must have
            the same order. Values have two columns, id and value, in the weights' row order.
            """;

    private ApeNative() {}

    record Matrix(String[] labels, double[][] data) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean pcoa = "pcoa".equals(args[0]);
            if (!pcoa && !"moran".equals(args[0])) throw new IllegalArgumentException("Choose pcoa or moran");
            var allowed = pcoa ? Set.of("distance", "correction", "out")
                    : Set.of("values", "weights", "scaled", "na-rm", "alternative", "out");
            var opts = options(Arrays.copyOfRange(args, 1, args.length), allowed);
            Path matrix = Path.of(required(opts, pcoa ? "distance" : "weights"));
            transaction(opts, "ape-" + args[0], (dir, manifest) -> {
                var input = readMatrix(matrix);
                manifest.put("matrix_sha256", hash(matrix));
                manifest.put("observations", input.labels.length);
                List<String> warnings = new ArrayList<>();
                if (pcoa) {
                    ApePcoa.write(input, opts.getOrDefault("correction", "none"), dir, manifest, warnings);
                } else {
                    Path values = Path.of(required(opts, "values"));
                    var response = readValues(values, input.labels);
                    String alternative = opts.getOrDefault("alternative", "two.sided");
                    var result = ApeMoran.calculate(response, input.data, bool(opts, "na-rm", false),
                            bool(opts, "scaled", false), alternative, warnings);
                    table(dir.resolve("moran.tsv"), List.of("observed", "expected", "sd", "p.value"),
                            Collections.singletonList(result.fields()));
                    manifest.put("values_sha256", hash(values));
                    manifest.put("finite_observations", Arrays.stream(response).filter(Double::isFinite).count());
                    manifest.put("alternative", alternative);
                    manifest.put("scaled", bool(opts, "scaled", false));
                    manifest.put("na_rm", bool(opts, "na-rm", false));
                }
                if (!warnings.isEmpty()) {
                    Files.writeString(dir.resolve("WARNINGS.md"), String.join("\n", warnings) + "\n");
                    for (String w : warnings) err.println("Warning: " + w);
                }
            });
            out.println("Wrote " + args[0] + " results to " + opts.get("out"));
            return 0;
        } catch (NoSuchFileException absent) {
            err.println("SKIP3. Missing input: " + absent.getFile());
            return 3;
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage());
            return 2;
        }
    }

    private static Matrix readMatrix(Path path) throws IOException {
        try (var in = textReader(path)) {
            String first = in.readLine();
            if (first == null) throw new IOException("Missing square matrix header: " + path);
            String[] header = first.split("\t", -1);
            if (header.length < 3 || !header[0].equals("id"))
                throw new IOException("Expected id header and at least two observation columns");
            String[] labels = Arrays.copyOfRange(header, 1, header.length);
            Set<String> ids = new HashSet<>();
            for (String id : labels)
                if (id.isBlank() || !ids.add(id)) throw new IOException("Empty or duplicate matrix label: " + id);
            double[][] data = new double[labels.length][];
            for (int i = 0; i < labels.length; i++) {
                String[] cells = rowValues(in, labels[i], header.length);
                data[i] = new double[labels.length];
                for (int j = 0; j < labels.length; j++) data[i][j] = finite(cells[j+1], "matrix entry");
            }
            if (in.readLine() != null) throw new IOException("Extra matrix rows beyond named columns");
            return new Matrix(labels, data);
        }
    }

    private static double[] readValues(Path path, String[] labels) throws IOException {
        try (var in = textReader(path)) {
            if (!"id\tvalue".equals(in.readLine())) throw new IOException("Expected id and value as TSV column names");
            double[] values = new double[labels.length];
            for (int i = 0; i < values.length; i++) {
                String cell = rowValues(in, labels[i], 2)[1];
                values[i] = cell.isEmpty() || cell.equals("NA") || cell.equals("NaN")
                        ? Double.NaN : finite(cell, "observation at " + labels[i]);
            }
            if (in.readLine() != null) throw new IOException("Extra value rows beyond the weights matrix");
            return values;
        }
    }

    private static String[] rowValues(BufferedReader in, String expected, int columns) throws IOException {
        String line = in.readLine();
        if (line == null) throw new IOException("Missing row for " + expected);
        String[] cells = line.split("\t", -1);
        if (cells.length != columns || !cells[0].equals(expected))
            throw new IOException("Expected row " + expected + " with " + columns + " tab-separated fields in matrix order");
        return cells;
    }
}
