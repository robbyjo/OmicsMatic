/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

final class SaintExpressPrepareCli {
    private static final String HELP = """
            saintexpress prepare --counts MATRIX.tsv --design DESIGN.tsv --preys PREYS.tsv
                                 [--zeros keep|omit] --out NEW
            Counts: header prey followed by run IDs. Supply nonnegative integer counts.
            A dot denotes an absent interaction. Explicit zeros are submitted by default.
            Design: run, bait and role (T or C). Include each run exactly once.
            Preys: prey,length,gene or prey,gene or prey,length. Headers are tab-separated.
            Outputs are headerless interactions.txt, prey.txt and bait.txt for spectral-count scoring.
            """;

    private SaintExpressPrepareCli() {}
    private record Run(String id, String bait, String role) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("counts", "design", "preys", "zeros", "out"));
            return VariantScoreAnalysis.execute("SAINTexpress", "prepare", options, out, err, (dir, manifest, warnings) -> {
                Path design = Path.of(FollowupSupport.required(options, "design"));
                Path preys = Path.of(FollowupSupport.required(options, "preys"));
                Path counts = Path.of(FollowupSupport.required(options, "counts"));
                boolean keepZeros = switch (options.getOrDefault("zeros", "keep")) {
                    case "keep" -> true;
                    case "omit" -> false;
                    default -> throw new IOException("Use keep or omit for --zeros");
                };
                Map<String,Run> runs = design(design, dir.resolve("bait.txt"));
                Set<String> proteins = preys(preys, dir.resolve("prey.txt"));
                manifest.put("counts_sha256", FollowupSupport.hash(counts));
                manifest.put("design_sha256", FollowupSupport.hash(design));
                manifest.put("preys_sha256", FollowupSupport.hash(preys));
                manifest.put("zero_policy", keepZeros ? "keep" : "omit");
                manifest.put("run_count", runs.size());
                manifest.put("prey_count", proteins.size());
                convert(counts, runs, proteins, keepZeros, dir.resolve("interactions.txt"), manifest);
                var checked = SaintExpressNativeInputs.read(dir.resolve("interactions.txt"), dir.resolve("prey.txt"), dir.resolve("bait.txt"));
                if (checked.pairs().isEmpty()) warnings.add("No test observations were submitted. The prepared files contain no candidate test pairs.");
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Use saintexpress prepare --help.");
            return 2;
        }
    }

    private static Map<String,Run> design(Path file, Path output) throws IOException {
        Map<String,Run> runs = new LinkedHashMap<>();
        try (var reader = FollowupSupport.textReader(file); var writer = Files.newBufferedWriter(output)) {
            if (!"run\tbait\trole".equals(reader.readLine())) throw new IOException("Expected run, bait, role in the design header");
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = line.split("\t", -1);
                if (f.length != 3 || f[0].isBlank() || f[1].isBlank() || !(f[2].equals("T") || f[2].equals("C")))
                    throw new IOException("Expected nonempty run and bait IDs and role T or C in the design");
                if (runs.putIfAbsent(f[0], new Run(f[0],f[1],f[2])) != null) throw new IOException("Duplicate design run " + f[0]);
                writer.write(line);
                writer.write('\n');
            }
        }
        if (runs.values().stream().map(Run::role).distinct().count() != 2)
            throw new IOException("Declare both test (T) and negative-control (C) runs");
        return runs;
    }

    private static Set<String> preys(Path file, Path output) throws IOException {
        Set<String> ids = new HashSet<>();
        try (var reader = FollowupSupport.textReader(file); var writer = Files.newBufferedWriter(output)) {
            String header = reader.readLine();
            if (header == null || !Set.of("prey\tlength\tgene", "prey\tlength", "prey\tgene").contains(header))
                throw new IOException("Expected prey,length,gene or prey,length or prey,gene in the annotation header");
            boolean hasLength = header.contains("\tlength");
            int width = header.split("\t").length;
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != width || Arrays.stream(fields).anyMatch(String::isBlank) || !ids.add(fields[0]))
                    throw new IOException("Invalid or duplicate annotation for prey " + fields[0]);
                if (hasLength) {
                    try {
                        BigDecimal length = new BigDecimal(fields[1]);
                        if (length.signum() < 0 || !Double.isFinite(length.doubleValue())) throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Invalid sequence length for " + fields[0]);
                    }
                    writer.write(line);
                } else {
                    // The original reads numeric second fields as lengths. Its default length
                    // of zero keeps a numeric gene alias unambiguous in a three-column file.
                    writer.write(fields[0] + "\t0\t" + fields[1]);
                }
                writer.write('\n');
            }
        }
        if (ids.isEmpty()) throw new IOException("The prey annotation is empty");
        return ids;
    }

    private static void convert(Path source, Map<String,Run> runs, Set<String> proteins, boolean keepZeros,
                                Path output, Map<String,Object> manifest) throws IOException {
        Set<String> seen = new HashSet<>();
        long interactions = 0, missing = 0, zeros = 0, submittedTest = 0;
        try (var reader = FollowupSupport.textReader(source); var writer = Files.newBufferedWriter(output)) {
            String first = reader.readLine();
            String[] header = first == null ? new String[0] : first.split("\t", -1);
            if (header.length != runs.size() + 1 || !header[0].equals("prey"))
                throw new IOException("The count matrix must start with prey and contain every design run once");
            List<Run> columns = new ArrayList<>();
            Set<String> used = new HashSet<>();
            for (int i=1; i<header.length; i++) {
                Run run = runs.get(header[i]);
                if (run == null || !used.add(header[i])) throw new IOException("Unknown or repeated count column " + header[i]);
                columns.add(run);
            }
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != header.length || !proteins.contains(row[0]) || !seen.add(row[0]))
                    throw new IOException("Wrong width, unannotated or repeated count row for prey " + row[0]);
                for (int j=0; j<columns.size(); j++) {
                    Run run = columns.get(j);
                    String value = row[j+1];
                    if (value.equals(".")) { missing++; continue; }
                    int count;
                    try {
                        count = Integer.parseInt(value);
                        if (count < 0 || count > 65535) throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Use an integer count from 0 to 65535 or . at prey " + row[0] + ", run " + run.id());
                    }
                    if (count == 0) {
                        zeros++;
                        if (!keepZeros) continue;
                    }
                    writer.write(run.id() + "\t" + run.bait() + "\t" + row[0] + "\t" + count + "\n");
                    interactions++;
                    if (run.role().equals("T")) submittedTest++;
                }
            }
        }
        manifest.put("matrix_prey_rows", seen.size());
        manifest.put("absent_cells_in_matrix_rows", missing);
        manifest.put("explicit_zero_cells", zeros);
        manifest.put("submitted_test_rows", submittedTest);
        manifest.put("submitted_interaction_rows", interactions);
    }
}
