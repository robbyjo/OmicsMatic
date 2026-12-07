/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native depth-table and length-weighted bin summaries from the MetaBAT 2.12.1 workflows. */
final class MetaBatNative {
    private record NamedPath(String label, Path path) {}
    private record Depth(long length, double mean) {}
    private static final Set<String> DEPTH_OPTIONS = Set.of("out", "bams", "assembly", "percent-identity",
            "min-mapq", "min-contig", "include-edge-bases", "max-edge-bases", "no-variance");

    private static final class Inputs {
        final Map<String,String> hashes = new LinkedHashMap<>();

        Path input(Path path) throws IOException {
            Path absolute = path.toAbsolutePath().normalize();
            if (!hashes.containsKey(absolute.toString()))
                hashes.put(absolute.toString(), FollowupSupport.hash(absolute));
            return absolute;
        }

        List<NamedPath> list(Map<String,String> options, String option) throws IOException {
            Path file = input(Path.of(FollowupSupport.required(options, option)));
            var items = new ArrayList<NamedPath>();
            for (String line : Files.readAllLines(file)) {
                if (line.isBlank()) continue;
                String label = line.strip();
                if (label.indexOf('\t') >= 0) throw new IOException("Tabs cannot be used in a file-list entry");
                items.add(new NamedPath(label, input(file.getParent().resolve(label))));
            }
            if (items.isEmpty()) throw new IOException("Empty --" + option + " list");
            return items;
        }

        void verify() throws IOException {
            for (var entry : hashes.entrySet())
                if (!entry.getValue().equals(FollowupSupport.hash(Path.of(entry.getKey()))))
                    throw new IOException("Input changed during analysis: " + entry.getKey());
        }
    }

    private static String name(String text) throws IOException {
        int end = 0;
        while (end < text.length() && !Character.isWhitespace(text.charAt(end))) end++;
        if (end == 0) throw new IOException("Missing contig identifier");
        return text.substring(0, end);
    }

    private static String fixed2(double value) {
        return new BigDecimal(value).setScale(2, RoundingMode.HALF_EVEN).toPlainString();
    }

    private static Map<String,Object> bins(Path table, List<NamedPath> bins, Path output) throws IOException {
        var depths = new LinkedHashMap<String,Depth>();
        try (var reader = FollowupSupport.textReader(table)) {
            String header = reader.readLine();
            if (header == null || !header.startsWith("contigName\tcontigLen\ttotalAvgDepth\t"))
                throw new IOException("Expected an original JGI depth table with a BAM column");
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t", 4);
                if (row.length < 4) throw new IOException("Incomplete JGI depth row");
                // JGI's six-significant-digit output can use scientific notation for long contig lengths.
                long length = new BigDecimal(row[1]).longValueExact();
                double mean = Double.parseDouble(row[2]);
                if (length < 0 || !Double.isFinite(mean) || mean < 0) throw new IOException("Invalid contig depth or length");
                depths.put(name(row[0]), new Depth(length, mean));
            }
        }
        long missing = 0, occurrences = 0;
        try (var writer = Files.newBufferedWriter(output)) {
            writer.write("bin\ttotalLength\tAvgDepth\tStdDev\n");
            for (NamedPath bin : bins) {
                long length = 0;
                double weighted = 0;
                var matches = new ArrayList<Depth>();
                try (var reader = FollowupSupport.textReader(bin.path())) {
                    for (String line; (line = reader.readLine()) != null;) {
                        if (!line.startsWith(">") || line.length() == 1 || Character.isWhitespace(line.charAt(1))) continue;
                        occurrences++;
                        Depth d = depths.get(name(line.substring(1)));
                        if (d == null) {
                            missing++;
                        } else {
                            matches.add(d);
                            length = Math.addExact(length, d.length());
                            weighted += d.length() * d.mean();
                        }
                    }
                }
                double mean = length == 0 ? 0 : weighted / length;
                double variance = 0;
                if (length > 0) for (Depth d : matches) {
                    double difference = mean - d.mean();
                    variance += difference * difference * d.length() / length;
                }
                writer.write(bin.label() + "\t" + length + "\t" + fixed2(mean) + "\t" + fixed2(Math.sqrt(variance)) + "\n");
            }
        }
        return Map.of("bins", bins.size(), "contig_occurrences", occurrences, "missing_depth_rows", missing);
    }

    private static Map<String,Object> calculate(String op, Map<String,String> opts, Inputs inputs, Path output) throws IOException {
        if (op.equals("bin-depths")) {
            Path table = inputs.input(Path.of(FollowupSupport.required(opts, "depth")));
            return bins(table, inputs.list(opts, "bins"), output);
        }
        boolean edges = FollowupSupport.bool(opts, "include-edge-bases", false);
        int edge = FollowupSupport.integer(opts, "max-edge-bases", 75, 0, Integer.MAX_VALUE);
        int minLength = FollowupSupport.integer(opts, "min-contig", 1, 0, Integer.MAX_VALUE);
        int mapq = FollowupSupport.integer(opts, "min-mapq", 0, 0, 255);
        float identity = (float)(FollowupSupport.integer(opts, "percent-identity", 97, 0, 100) / 100.0);
        boolean variance = !FollowupSupport.bool(opts, "no-variance", false);
        var options = new MetaBatDepth.Options(identity, mapq, edges ? 0 : edge, minLength, variance);
        Path assembly = opts.containsKey("assembly") ? inputs.input(Path.of(opts.get("assembly"))) : null;
        var bams = inputs.list(opts, "bams").stream().map(NamedPath::path).toList();
        return MetaBatDepth.calculate(bams, assembly, options, output);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        String op = args[0];
        try {
            var allowed = switch (op) {
                case "depth" -> DEPTH_OPTIONS;
                case "bin-depths" -> Set.of("out", "depth", "bins");
                default -> throw new IllegalArgumentException("Unknown native MetaBAT2 operation " + op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            int[] exit = {0};
            FollowupSupport.transaction(opts, "metabat2-" + op, (stage, manifest) -> {
                Path product = stage.resolve(op.equals("depth") ? "depth.tsv" : "bin-depths.tsv");
                var inputs = new Inputs();
                String warning = null;
                try {
                    var summary = calculate(op, opts, inputs, product);
                    inputs.verify();
                    manifest.put("native_summary", summary);
                    if (((Number)summary.getOrDefault("reads_missing_nm", 0)).longValue() > 0)
                        warning = "Reads lacked NM tags. Historical JGI can overestimate identity for M alignments without mismatch information. Check BAM edit-distance tags before interpreting coverage.";
                    if (((Number)summary.getOrDefault("undefined_variances", 0)).longValue() > 0) {
                        String msg = "One-base contigs have undefined sample variance. Their original -nan fields are retained. Use the mean coverage for those contigs.";
                        warning = warning == null ? msg : warning + "\n\n" + msg;
                    }
                    if (((Number)summary.getOrDefault("missing_depth_rows", 0)).longValue() > 0)
                        warning = "Some bin contigs lacked depth rows and contributed zero length and depth, as in the original helper. Check the contig identifiers and completeness of the supplied table.";
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warning = "SKIP3. Restore the missing input " + missing.getMessage() + " and rerun in a new directory.";
                } catch (RuntimeException | IOException invalid) {
                    exit[0] = 2;
                    warning = "FAIL2. " + invalid.getMessage() + ". Check the inputs and options, then rerun in a new directory.";
                }
                if (exit[0] != 0) Files.deleteIfExists(product);
                if (warning != null) {
                    Files.writeString(stage.resolve("WARNINGS.md"), "# MetaBAT2 analysis warnings\n\n" + warning + "\n");
                    err.println(warning);
                }
                String status = exit[0] == 0 ? (warning == null ? "completed" : "completed-with-warnings")
                        : (exit[0] == 3 ? "skipped" : "failed");
                manifest.put("input_sha256", inputs.hashes);
                manifest.put("analysis_status", status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        new Gson().toJson(Map.of("status", status, "exit_code", exit[0])) + "\n");
            });
            if (exit[0] == 0) out.println("Wrote MetaBAT2 " + op + " results to " + opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See metabat2 --help.");
            return 2;
        }
    }

    private MetaBatNative() {}
}
