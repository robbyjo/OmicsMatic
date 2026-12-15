/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import org.apache.commons.csv.CSVFormat;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;

/** Calls an installed, versioned CellRank and checks its outputs against the input AnnData. */
final class CellrankOriginal {
    private CellrankOriginal() {}

    static void run(String operation, CellrankData data, Map<String,String> options, Path input,
                    Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        boolean velocity = operation.equals("velocity");
        if (!velocity && !operation.equals("cytotrace")) throw new IOException("Unknown CellRank operation");
        String expected = options.getOrDefault("expected-version", "2.0.2");
        String python = options.getOrDefault("python", "python");
        int timeout = FollowupSupport.integer(options, "timeout", 3600, 1, Integer.MAX_VALUE);
        String inputHash = FollowupSupport.hash(input);
        Path worker = out.resolve("run.py"), log = out.resolve("runtime.log");
        try (var source = CellrankOriginal.class.getResourceAsStream("/org/jlinalg/cellrank/run.py")) {
            if (source == null) throw new IOException("Missing CellRank worker. Restore the complete OmicsMatic JAR");
            Files.copy(source, worker);
        }
        try {
            var command = new ArrayList<>(List.of(python, "-B", worker.toAbsolutePath().toString(), operation,
                    "--input", input.toAbsolutePath().toString(), "--out", out.toAbsolutePath().toString(),
                    "--expected-version", expected));
            for (String opt : List.of("jobs","graph","attr","xkey","vkey","similarity","softmax-scale","model",
                    "n-samples","seed","layer","n-genes","aggregation","use-raw","transition","threshold-scheme",
                    "frac-to-keep","b","nu")) {
                if (options.containsKey(opt)) {
                    command.add("--" + opt);
                    command.add(options.get(opt));
                }
            }
            var builder = new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(log.toFile());
            builder.environment().put("PYTHONIOENCODING", "utf-8");
            Process child;
            try { child = builder.start(); }
            catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot start " + python + ". Supply --python with CellRank " + expected + " installed");
            }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("CellRank exceeded " + timeout + " seconds. Check input dimensions and raise --timeout for a larger fit");
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly();
                    child.waitFor();
                }
            }
            if (child.exitValue() != 0) {
                String detail;
                try (var f = new RandomAccessFile(log.toFile(), "r")) {
                    byte[] tail = new byte[(int)Math.min(8192, f.length())];
                    f.seek(f.length() - tail.length); f.readFully(tail);
                    detail = new String(tail, StandardCharsets.UTF_8).strip();
                }
                if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original CellRank exited " + child.exitValue() + ". " + detail);
            }
            JsonObject receipt;
            try (var reader = Files.newBufferedReader(out.resolve("runtime.json"))) {
                receipt = JsonParser.parseReader(reader).getAsJsonObject();
            }
            if (!expected.equals(receipt.get("cellrank_version").getAsString()) ||
                    !operation.equals(receipt.get("operation").getAsString()) ||
                    data.cells.length != receipt.get("cells").getAsInt() || data.genes.length != receipt.get("genes").getAsInt() ||
                    !inputHash.equals(receipt.get("input_sha256").getAsString()) || !inputHash.equals(FollowupSupport.hash(input)))
                throw new IOException("CellRank result, version or source axes disagree with the requested H5AD. Restore stable inputs and retry");
            boolean transition = velocity || options.getOrDefault("transition","false").equals("true");
            var expectedFiles = new ArrayList<>(List.of("cells.tsv"));
            if (!velocity) expectedFiles.add("genes.tsv");
            if (transition) expectedFiles.add("transition.mtx");
            var hashes = receipt.getAsJsonObject("output_sha256");
            if (hashes.size() != expectedFiles.size()) throw new IOException("CellRank returned an unexpected number of result files");
            for (String file : expectedFiles) {
                if (!hashes.has(file) || !FollowupSupport.hash(out.resolve(file)).equals(hashes.get(file).getAsString()))
                    throw new IOException("CellRank output bytes disagree with the recorded digest for " + file);
            }
            checkTable(out.resolve("cells.tsv"), data.cells, velocity ? List.of("cell_id")
                    : List.of("cell_id","ct_num_exp_genes","ct_score","ct_pseudotime"));
            if (!velocity) {
                long selected = checkTable(out.resolve("genes.tsv"), data.genes, List.of("gene_id","ct_gene_corr","ct_correlates"));
                if (selected != receipt.get("selected_genes").getAsLong()) throw new IOException("Selected gene count disagrees with runtime.json");
            }
            if (transition) {
                if (receipt.get("transition_rows").getAsInt() != data.cells.length || receipt.get("transition_cols").getAsInt() != data.cells.length)
                    throw new IOException("Original transition shape disagrees with the H5AD cell axis");
                checkTransition(out.resolve("transition.mtx"), data.cells.length, receipt.get("transition_nnz").getAsLong());
            }
            for (var warning : receipt.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
            manifest.put("input_sha256", inputHash);
            manifest.put("cellrank_version", expected);
            manifest.put("cells", data.cells.length);
            manifest.put("genes", data.genes.length);
            manifest.put("transition_nnz", receipt.get("transition_nnz").getAsLong());
        } finally {
            Files.deleteIfExists(worker);
        }
    }

    private static long checkTable(Path path, String[] axis, List<String> columns) throws IOException {
        int index = 0;
        long selected = 0;
        try (var reader = Files.newBufferedReader(path);
             var records = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            var iterator = records.iterator();
            if (!iterator.hasNext() || !iterator.next().toList().equals(columns)) throw new IOException("Unexpected table header in " + path.getFileName());
            while (iterator.hasNext()) {
                var row = iterator.next();
                if (index >= axis.length || row.size() != columns.size() || !row.get(0).equals(axis[index++]))
                    throw new IOException("Table axes disagree with the input in " + path.getFileName());
                if (columns.size() == 4) {
                    int count = Integer.parseInt(row.get(1));
                    double score = Double.parseDouble(row.get(2)), time = Double.parseDouble(row.get(3));
                    if (count < 0 || !(score >= 0 && score <= 1) || !(time >= 0 && time <= 1) || Math.abs(score + time - 1) > 1e-7)
                        throw new IOException("Invalid upstream CytoTRACE score or pseudotime");
                } else if (columns.size() == 3) {
                    boolean included = row.get(2).equals("true");
                    if (!included && !row.get(2).equals("false")) throw new IOException("Invalid gene selection flag");
                    if (included || !row.get(1).equals("NA")) {
                        double corr = Double.parseDouble(row.get(1));
                        if (!Double.isFinite(corr) || Math.abs(corr) > 1.00001) throw new IOException("Invalid gene correlation");
                    }
                    if (included) selected++;
                }
            }
        }
        if (index != axis.length) throw new IOException("Missing axis entries in " + path.getFileName());
        return selected;
    }

    static void checkTransition(Path path, int cells, long expectedNnz) throws IOException {
        double[] sums = new double[cells];
        long entries = 0;
        try (var reader = Files.newBufferedReader(path)) {
            if (!"%%MatrixMarket matrix coordinate real general".equalsIgnoreCase(reader.readLine()))
                throw new IOException("Expected a general real coordinate Matrix Market transition file");
            String line;
            do { line = reader.readLine(); } while (line != null && (line.isBlank() || line.startsWith("%")));
            if (line == null) throw new IOException("Missing transition dimensions");
            var shape = line.strip().split("\\s+");
            if (shape.length != 3 || Integer.parseInt(shape[0]) != cells || Integer.parseInt(shape[1]) != cells ||
                    Long.parseLong(shape[2]) != expectedNnz) throw new IOException("Unexpected transition dimensions or number of entries");
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("%")) continue;
                var fields = line.strip().split("\\s+");
                if (fields.length != 3) throw new IOException("Expected three fields per transition entry");
                int row = Integer.parseInt(fields[0]) - 1, col = Integer.parseInt(fields[1]) - 1;
                double p = Double.parseDouble(fields[2]);
                if (row < 0 || row >= cells || col < 0 || col >= cells || !(p > 0 && p <= 1.0000001))
                    throw new IOException("Invalid cell coordinate or transition probability");
                sums[row] += p;
                entries++;
            }
        }
        if (entries != expectedNnz) throw new IOException("Transition entry count differs from runtime.json");
        for (double s : sums) if (Math.abs(s - 1) > 1.1e-7) throw new IOException("Transition row probabilities do not sum to one");
    }
}
