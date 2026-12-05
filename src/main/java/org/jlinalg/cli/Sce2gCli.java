/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

final class Sce2gCli {
    private Sce2gCli() {}

    private static final String HELP =
            """
sce2g score --features FILE.tsv[.gz] --model multiome|atac|PINNED_BUNDLE_DIR --out NEW
            [--cell-type-column NAME] [--id-columns FIELD1,FIELD2]
            [--epsilon 0.01] [--tpm-threshold VALUE] [--rank-memory-mib 128]
Apply the released scE2G v1.3 power-law classifier to supplied human enhancer–gene features.
By default ranks span the complete table, as in one source job. Use --cell-type-column CellType
to rank interleaved cell types separately. Default RNA_pseudobulkTPM thresholds are 1 for
Multiome and 0 for ATAC. Zero disables the filter. Supply complete cell-type candidate tables.
results/scores.tsv.gz retains input row numbers and requested identifiers. A nonzero singleton
raw score has an undefined normalized rank. Check WARNINGS.md and results/run.json before use.
Rank memory is the per-partition sorting budget. Larger partitions use an external sort.
Missing inputs skip (3), invalid values or mismatched models fail (2). See docs/literature/sce2g/WORKFLOW.md.
sce2g score-original --help    Run the original pinned Python application.
""";
    private static final Set<String> OPTIONS =
            Set.of(
                    "features",
                    "model",
                    "out",
                    "id-columns",
                    "cell-type-column",
                    "epsilon",
                    "tpm-threshold",
                    "rank-memory-mib");
    private static final Set<String> RESERVED =
            Set.of("input_row", "E2G.Score", "E2G.Score.qnorm", "E2G.Score.qnorm.ignoreTPM");
    private static final Set<String> PANDAS_NA =
            Set.of(
                    "",
                    "#N/A",
                    "#N/A N/A",
                    "#NA",
                    "-1.#IND",
                    "-1.#QNAN",
                    "-NaN",
                    "-nan",
                    "1.#IND",
                    "1.#QNAN",
                    "<NA>",
                    "N/A",
                    "NA",
                    "NULL",
                    "NaN",
                    "n/a",
                    "nan",
                    "null");
    private static final CSVFormat TSV =
            CSVFormat.TDF
                    .builder()
                    .setHeader()
                    .setSkipHeaderRecord(true)
                    .setIgnoreSurroundingSpaces(false)
                    .setTrim(false)
                    .setIgnoreEmptyLines(true)
                    .get();
    private static final int BUFFER = 65536;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("score-original"))
            return Sce2gOriginalCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (!args[0].equals("score")) {
            err.println("FAIL2. Choose sce2g score or score-original.");
            return 2;
        }
        try {
            var opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            String dest = FollowupSupport.required(opt, "out");
            int[] code = {0};
            FollowupSupport.externalTransaction(
                    Map.of("out", dest),
                    "sce2g-score",
                    (stage, manifest) -> {
                        manifest.put("options", opt);
                        Path work = Files.createTempDirectory(stage, ".sce2g-");
                        var warnings = new ArrayList<String>();
                        try {
                            Path input =
                                    Path.of(FollowupSupport.required(opt, "features"))
                                            .toAbsolutePath()
                                            .normalize();
                            if (!Files.isRegularFile(input) || !Files.isReadable(input))
                                throw new FileNotFoundException(
                                        "Restore the readable --features table: " + input);
                            var pins = new LinkedHashMap<Path, String>();
                            Sce2gModel model =
                                    Sce2gModel.load(FollowupSupport.required(opt, "model"), pins);
                            double eps = FollowupSupport.number(opt, "epsilon", .01);
                            double tpm =
                                    FollowupSupport.number(opt, "tpm-threshold", model.edition.tpm);
                            int mib = FollowupSupport.integer(opt, "rank-memory-mib", 128, 1, 4096);
                            pins.put(input, FollowupSupport.hash(input));
                            var recorded = new LinkedHashMap<String, String>();
                            pins.forEach((p, h) -> recorded.put(p.toString(), h));
                            manifest.put("input_sha256", recorded);
                            var result = Files.createDirectory(work.resolve("results"));
                            Map<String, Object> report =
                                    score(input, model, eps, tpm, mib, opt, work, result, warnings);
                            RegenieRuntime.verify(pins);
                            report.put(
                                    "status",
                                    warnings.isEmpty() ? "completed" : "completed-with-warnings");
                            report.put("warnings", warnings);
                            report.put("features_sha256", pins.get(input));
                            report.put(
                                    "outputs_sha256",
                                    Map.of(
                                            "scores.tsv.gz",
                                            FollowupSupport.hash(result.resolve("scores.tsv.gz"))));
                            Files.writeString(
                                    result.resolve("run.json"), RegenieRuntime.json(report) + "\n");
                            Files.move(result, stage.resolve("results"));
                            manifest.put("analysis_status", report.get("status"));
                        } catch (FileNotFoundException missing) {
                            code[0] = 3;
                            manifest.put("analysis_status", "skipped");
                            warnings.add("SKIP3. " + missing.getMessage());
                        } catch (IOException
                                | IllegalArgumentException
                                | IllegalStateException
                                | UncheckedIOException bad) {
                            code[0] = 2;
                            manifest.put("analysis_status", "failed");
                            warnings.add(
                                    "FAIL2. "
                                            + bad.getMessage()
                                            + " Check the inputs, model, and scratch space; retry"
                                            + " in a new output directory.");
                        } finally {
                            PredictDbTraining.remove(work);
                        }
                        if (!warnings.isEmpty()) {
                            Files.write(stage.resolve("WARNINGS.md"), warnings);
                            warnings.forEach(err::println);
                        }
                    });
            if (code[0] == 0)
                out.println("Wrote scE2G scores to " + Path.of(dest, "results", "scores.tsv.gz"));
            return code[0];
        } catch (Exception ex) {
            err.println(
                    "FAIL2. "
                            + ex.getMessage()
                            + " Use sce2g score --help and a new output directory.");
            return 2;
        }
    }

    private static Map<String, Object> score(
            Path input,
            Sce2gModel model,
            double epsilon,
            double threshold,
            int mib,
            Map<String, String> opt,
            Path work,
            Path result,
            List<String> warnings)
            throws IOException {
        String group =
                opt.containsKey("cell-type-column")
                        ? FollowupSupport.required(opt, "cell-type-column")
                        : null;
        var ids = new LinkedHashSet<String>();
        if (group != null) ids.add(group);
        if (opt.containsKey("id-columns")) {
            var userIds = new HashSet<String>();
            for (String name : opt.get("id-columns").split(",", -1)) {
                if (name.isBlank() || !userIds.add(name))
                    throw new IOException("Specify nonempty unique --id-columns.");
                ids.add(name);
            }
        }
        if (ids.stream().anyMatch(RESERVED::contains))
            throw new IOException("An identifier collides with an output score or input_row.");
        var groups = new LinkedHashMap<String, Partition>();
        var ordered = new ArrayList<Partition>();
        Path rows = work.resolve("rows.bin");
        long n = 0, filtered = 0;
        boolean useTpm, multiple = false;
        String firstType = null;
        Numeric[] parsers = new Numeric[model.features.size()];
        Arrays.setAll(parsers, i -> new Numeric(model.features.get(i)));
        Numeric tpmParser = new Numeric("RNA_pseudobulkTPM");
        try (var reader = reader(input);
                var table = TSV.parse(reader);
                var saved =
                        new DataOutputStream(
                                new BufferedOutputStream(Files.newOutputStream(rows), BUFFER));
                var shards = new Streams(false)) {
            List<String> header = table.getHeaderNames();
            if (header.stream().anyMatch(String::isBlank)
                    || new HashSet<>(header).size() != header.size())
                throw new IOException("Feature table requires named, unique columns.");
            int[] ix = indices(header, model.features), metadata = indices(header, ids);
            int gi = group == null ? -1 : header.indexOf(group),
                    ci = header.indexOf("CellType"),
                    ti = header.indexOf("RNA_pseudobulkTPM");
            useTpm = ti >= 0 && threshold != 0;
            if (threshold != 0 && ti < 0)
                warnings.add(
                        "RNA_pseudobulkTPM is absent. The original leaves normalized scores"
                            + " unfiltered. Supply this column to apply the requested expression"
                            + " threshold.");
            double[] values = new double[ix.length];
            for (CSVRecord row : table) {
                n++;
                if (!row.isConsistent()) throw new IOException("Ragged feature row " + n);
                if ((n & 0xffff) == 0 && Thread.currentThread().isInterrupted())
                    throw new InterruptedIOException("scE2G scoring was interrupted.");
                String key = gi < 0 ? "" : row.get(gi);
                if (gi >= 0 && (key.isBlank() || PANDAS_NA.contains(key)))
                    throw new IOException(
                            "Missing cell-type label at input row "
                                    + n
                                    + ". Supply labels to partition this table.");
                if (gi < 0 && ci >= 0 && !multiple) {
                    String label = row.get(ci);
                    if (firstType == null) firstType = label;
                    else multiple = !firstType.equals(label);
                }
                Partition part = groups.get(key);
                if (part == null) {
                    part = new Partition(ordered.size(), work);
                    groups.put(key, part);
                    ordered.add(part);
                }
                for (int i = 0; i < ix.length; i++) values[i] = parsers[i].value(row.get(ix[i]), n);
                double prob = model.probability(values, epsilon);
                boolean keep = !useTpm || tpmParser.value(row.get(ti), n) >= threshold;
                if (!keep) filtered++;
                shards.write(part, prob);
                part.count++;
                saved.writeInt(part.id);
                saved.writeDouble(prob);
                saved.writeBoolean(keep);
                for (int col : metadata) {
                    byte[] bytes = row.get(col).getBytes(StandardCharsets.UTF_8);
                    saved.writeInt(bytes.length);
                    saved.write(bytes);
                }
            }
        }
        if (n == 0)
            throw new IOException(
                    "Empty feature table. Supply at least one complete candidate row.");
        if (multiple)
            warnings.add(
                    "The input has multiple CellType values. Scores were normalized together. Use"
                        + " --cell-type-column CellType to reproduce separate source jobs.");
        var substitutions = new LinkedHashMap<String, Long>();
        for (Numeric parser : parsers) substitutions.put(parser.name, parser.replaced);
        if (useTpm) substitutions.put(tpmParser.name, tpmParser.replaced);
        long replaced = substitutions.values().stream().mapToLong(Long::longValue).sum();
        if (replaced > 0)
            warnings.add(
                    "Original preprocessing replaced "
                            + replaced
                            + " missing or infinite predictor/TPM values with zero. Inspect"
                            + " replaced_values_by_column in results/run.json.");
        long maxScores = Math.min((long) mib * 131072L, Integer.MAX_VALUE - 8L);
        // Keep headroom for the model, input parser, compressed streams and output.
        maxScores = Math.min(maxScores, Math.max(1, Runtime.getRuntime().maxMemory() / 24));
        int spills = 0;
        long singletons = 0;
        for (Partition part : ordered) {
            if (part.count == 1) singletons++;
            if (Sce2gRanks.normalize(part.raw, part.norm, part.count, (int) maxScores, work, model))
                spills++;
            Files.delete(part.raw);
        }
        if (singletons > 0)
            warnings.add(
                    singletons
                            + " single-row normalization groups. The source yields an undefined"
                            + " quantile for a nonzero singleton raw score; use a complete"
                            + " cell-type table for ranking.");
        emit(result.resolve("scores.tsv.gz"), rows, n, ordered, ids, useTpm);
        var report = new LinkedHashMap<String, Object>();
        report.put("source_commit", Sce2gModel.COMMIT);
        report.put("model", model.edition.id);
        report.put("model_sha256", model.edition.modelHash);
        report.put("quantiles_sha256", model.edition.curveHash);
        report.put("feature_order", model.features);
        report.put("epsilon", epsilon);
        report.put("tpm_threshold", threshold);
        report.put("tpm_filter_applied", useTpm);
        report.put("rows_filtered_by_tpm", filtered);
        report.put("input_rows", n);
        report.put("normalization_groups", ordered.size());
        report.put("cell_type_column", group);
        report.put("singleton_groups", singletons);
        report.put("rank_memory_mib", mib);
        report.put("effective_sort_capacity_rows", maxScores);
        report.put("externally_sorted_groups", spills);
        report.put("replaced_values_by_column", substitutions);
        return report;
    }

    private static final class Partition {
        final int id;
        final Path raw, norm;
        long count, read;

        Partition(int id, Path work) {
            this.id = id;
            raw = work.resolve("g" + id + ".raw");
            norm = work.resolve("g" + id + ".norm");
        }
    }

    /**
     * Limit file descriptors for interleaved cell types; reopened normalized readers resume at the
     * next row.
     */
    private static final class Streams implements AutoCloseable {
        final boolean reading;
        final Map<Integer, Closeable> streams = new LinkedHashMap<>(16, .75f, true);

        Streams(boolean reading) {
            this.reading = reading;
        }

        private Closeable get(Partition p) throws IOException {
            var s = streams.get(p.id);
            if (s != null) return s;
            if (streams.size() >= 32) {
                var it = streams.values().iterator();
                it.next().close();
                it.remove();
            }
            if (reading) {
                var f = Files.newInputStream(p.norm);
                try {
                    f.skipNBytes(p.read * 8);
                    s = new DataInputStream(new BufferedInputStream(f, BUFFER));
                } catch (IOException e) {
                    f.close();
                    throw e;
                }
            } else {
                s =
                        new DataOutputStream(
                                new BufferedOutputStream(
                                        Files.newOutputStream(
                                                p.raw,
                                                StandardOpenOption.CREATE,
                                                StandardOpenOption.APPEND),
                                        BUFFER));
            }
            streams.put(p.id, s);
            return s;
        }

        void write(Partition p, double x) throws IOException {
            ((DataOutputStream) get(p)).writeDouble(x);
        }

        double read(Partition p) throws IOException {
            double x = ((DataInputStream) get(p)).readDouble();
            p.read++;
            return x;
        }

        public void close() throws IOException {
            IOException failure = null;
            for (var s : streams.values())
                try {
                    s.close();
                } catch (IOException e) {
                    if (failure == null) failure = e;
                    else failure.addSuppressed(e);
                }
            if (failure != null) throw failure;
        }
    }

    private static BufferedReader reader(Path file) throws IOException {
        InputStream raw = Files.newInputStream(file);
        try {
            return new BufferedReader(
                    new InputStreamReader(
                            file.toString().endsWith(".gz")
                                    ? new GZIPInputStream(raw, BUFFER)
                                    : raw,
                            StandardCharsets.UTF_8),
                    BUFFER);
        } catch (IOException e) {
            raw.close();
            throw e;
        }
    }

    private static int[] indices(List<String> header, Collection<String> required)
            throws IOException {
        int[] result = new int[required.size()];
        int i = 0;
        for (String name : required) {
            int index = header.indexOf(name);
            if (index < 0)
                throw new IOException("Missing required feature or identifier column: " + name);
            result[i++] = index;
        }
        return result;
    }

    private static final class Numeric {
        final String name;
        long replaced;
        boolean bools, numbers;

        Numeric(String name) {
            this.name = name;
        }

        double value(String raw, long row) throws IOException {
            if (PANDAS_NA.contains(raw)) {
                replaced++;
                return 0;
            }
            if (raw.equalsIgnoreCase("true") || raw.equalsIgnoreCase("false")) {
                if (numbers)
                    throw new IOException(
                            "Inconsistent numeric and Boolean values for "
                                    + name
                                    + " at row "
                                    + row);
                bools = true;
                return Boolean.parseBoolean(raw) ? 1 : 0;
            }
            if (bools)
                throw new IOException(
                        "Inconsistent Boolean and numeric values for " + name + " at row " + row);
            numbers = true;
            if (raw.equalsIgnoreCase("inf")
                    || raw.equalsIgnoreCase("+inf")
                    || raw.equalsIgnoreCase("-inf")
                    || raw.equalsIgnoreCase("infinity")
                    || raw.equalsIgnoreCase("+infinity")
                    || raw.equalsIgnoreCase("-infinity")) {
                replaced++;
                return 0;
            }
            try {
                double x = Double.parseDouble(raw);
                if (!Double.isFinite(x)) throw new NumberFormatException();
                if (raw.indexOf('x') >= 0
                        || raw.indexOf('X') >= 0
                        || "fFdD".indexOf(raw.charAt(raw.length() - 1)) >= 0)
                    throw new NumberFormatException();
                return x;
            } catch (NumberFormatException ex) {
                throw new IOException(
                        "Invalid numeric value in "
                                + name
                                + " at input row "
                                + row
                                + ". Supply a numeric feature or a source missing-value token.");
            }
        }
    }

    private static void emit(
            Path output, Path rows, long count, List<Partition> parts, Set<String> ids, boolean tpm)
            throws IOException {
        try (var writer =
                        new BufferedWriter(
                                new OutputStreamWriter(
                                        new GZIPOutputStream(
                                                new BufferedOutputStream(
                                                        Files.newOutputStream(output), BUFFER),
                                                BUFFER),
                                        StandardCharsets.UTF_8),
                                BUFFER);
                var data =
                        new DataInputStream(
                                new BufferedInputStream(Files.newInputStream(rows), BUFFER));
                var shards = new Streams(true)) {
            writer.write("input_row");
            for (String name : ids) {
                writer.write('\t');
                writer.write(quote(name));
            }
            writer.write("\tE2G.Score\tE2G.Score.qnorm");
            if (tpm) writer.write("\tE2G.Score.qnorm.ignoreTPM");
            writer.write('\n');
            for (long row = 1; row <= count; row++) {
                Partition p = parts.get(data.readInt());
                double raw = data.readDouble();
                boolean keep = data.readBoolean();
                writer.write(Long.toString(row));
                for (int i = 0; i < ids.size(); i++) {
                    int len = data.readInt();
                    byte[] bytes = new byte[len];
                    data.readFully(bytes);
                    writer.write('\t');
                    writer.write(quote(new String(bytes, StandardCharsets.UTF_8)));
                }
                double q = shards.read(p);
                writer.write('\t');
                writer.write(Double.toString(raw));
                writer.write('\t');
                numeric(writer, keep ? q : 0);
                if (tpm) {
                    writer.write('\t');
                    numeric(writer, q);
                }
                writer.write('\n');
            }
            if (data.read() != -1 || parts.stream().anyMatch(p -> p.count != p.read))
                throw new IOException("Result and input row axes differ.");
        }
    }

    private static void numeric(BufferedWriter out, double x) throws IOException {
        // pandas to_csv uses an empty field for NaN by default.
        if (!Double.isNaN(x)) out.write(Double.toString(x));
    }

    private static String quote(String x) {
        if (x.indexOf('\t') < 0 && x.indexOf('\n') < 0 && x.indexOf('\r') < 0 && x.indexOf('"') < 0)
            return x;
        return "\"" + x.replace("\"", "\"\"") + "\"";
    }
}
