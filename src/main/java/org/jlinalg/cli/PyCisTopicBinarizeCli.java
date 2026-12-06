/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.singlecell.TopicBinarization;
import org.jlinalg.singlecell.TopicBinarization.Method;

final class PyCisTopicBinarizeCli {
    private PyCisTopicBinarizeCli() { }

    private static final String HELP = """
        pycistopic binarize --matrix PROBABILITIES.tsv[.gz] --out NEW_DIR
          [--target region|cell] [--method otsu|yen|li|ntop] [--smooth true|false]
          [--nbins 100] [--ntop 2000]

        Each row describes one region or cell. Its first field is a unique identifier and the
        remaining columns are fitted topic probabilities, with a unique topic name in each header.
        The default method is Otsu. Results include membership, feature scores and per-topic cutoffs.
        """;

    private record Matrix(String[] topics, List<String> features, List<double[]> rows) { }

    private static Matrix read(Path source, boolean smooth) throws IOException {
        try (var reader = FollowupSupport.textReader(source)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("The topic matrix is empty");
            String[] fields = line.split("\\t", -1);
            if (fields.length < 2) throw new IOException("Supply an identifier column followed by at least one topic");
            String[] topics = Arrays.copyOfRange(fields, 1, fields.length);
            Set<String> seen = new HashSet<>();
            for (String topic : topics) if (topic.isBlank() || !seen.add(topic))
                throw new IOException("Topic headers must be nonblank and unique: " + topic);
            seen.clear();
            List<String> features = new ArrayList<>();
            List<double[]> rows = new ArrayList<>();
            while ((line = reader.readLine()) != null) {
                String[] cells = line.split("\\t", -1);
                if (cells.length != fields.length || cells[0].isBlank() || !seen.add(cells[0]))
                    throw new IOException("Invalid row width, empty or duplicate feature at line " + (rows.size() + 2));
                double[] probabilities = new double[topics.length];
                for (int k = 0; k < topics.length; k++) {
                    double p = FollowupSupport.finite(cells[k + 1], "probability for " + cells[0] + " in " + topics[k]);
                    if (p < 0 || p > 1) throw new IOException("Probability outside [0,1] for " + cells[0] + " in " + topics[k]);
                    probabilities[k] = p;
                }
                if (smooth) TopicBinarization.smooth(probabilities);
                features.add(cells[0]);
                rows.add(probabilities);
            }
            if (rows.isEmpty()) throw new IOException("A feature row is required");
            return new Matrix(topics, features, rows);
        }
    }

    private static void analyze(Map<String,String> options, Path stage, Map<String,Object> manifest) throws IOException {
        var path = Path.of(FollowupSupport.required(options, "matrix")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new NoSuchFileException(path.toString());
        String target = options.getOrDefault("target", "region");
        if (!Set.of("region", "cell").contains(target)) throw new IOException("--target must be region or cell");
        Method method = Method.parse(options.getOrDefault("method", "otsu"));
        boolean smooth = FollowupSupport.bool(options, "smooth", true);
        int bins = FollowupSupport.integer(options, "nbins", 100, 2, Integer.MAX_VALUE - 8);
        int ntop = FollowupSupport.integer(options, "ntop", 2000, 0, Integer.MAX_VALUE);
        String before = FollowupSupport.hash(path);
        Matrix matrix = read(path, smooth);
        if (!FollowupSupport.hash(path).equals(before)) throw new IOException("The topic matrix changed while being read");
        manifest.put("input_sha256", before);
        manifest.put("target", target);
        manifest.put("method", method.toString());
        manifest.put("smooth", smooth);
        manifest.put("bins", bins);
        manifest.put("ntop", ntop);
        manifest.put("features", matrix.features.size());
        manifest.put("topics", Arrays.asList(matrix.topics));
        Path results = Files.createDirectory(stage.resolve("results"));
        try (var members = Files.newBufferedWriter(results.resolve("members.tsv"));
             var cutoffs = Files.newBufferedWriter(results.resolve("thresholds.tsv"))) {
            FollowupSupport.row(members, new String[]{"topic", "feature", "score"});
            FollowupSupport.row(cutoffs, new String[]{"topic", "threshold", "selected", "features"});
            double[] scores = new double[matrix.features.size()];
            for (int k = 0; k < matrix.topics.length; k++) {
                for (int i = 0; i < scores.length; i++) scores[i] = matrix.rows.get(i)[k];
                var selection = TopicBinarization.select(scores, method, bins, ntop);
                Integer[] ranked = Arrays.stream(selection.members()).boxed().toArray(Integer[]::new);
                Arrays.sort(ranked, Comparator.comparingDouble((Integer index) -> scores[index]).reversed());
                FollowupSupport.row(cutoffs, new String[]{matrix.topics[k], Double.toString(selection.threshold()),
                        Integer.toString(ranked.length), Integer.toString(scores.length)});
                for (int i : ranked)
                    FollowupSupport.row(members, new String[]{matrix.topics[k], matrix.features.get(i), Double.toString(scores[i])});
            }
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"binarize", "--help"})) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("matrix", "out", "target", "method", "smooth", "nbins", "ntop"));
            int[] status = {0};
            FollowupSupport.transaction(options, "pycistopic-binarize", (stage, manifest) -> {
                String warning = null;
                try {
                    analyze(options, stage, manifest);
                } catch (NoSuchFileException missing) {
                    status[0] = 3;
                    warning = "SKIP3. Supply a readable fitted topic probability matrix: " + missing.getMessage();
                } catch (IOException | IllegalArgumentException failure) {
                    status[0] = 2;
                    warning = "FAIL2. " + failure.getMessage() + ". Check the matrix and options, then retry with a fresh output directory.";
                }
                if (warning != null) {
                    Path partial = stage.resolve("results");
                    if (Files.exists(partial)) PredictDbTraining.remove(partial);
                    Files.writeString(stage.resolve("WARNINGS.md"), warning + System.lineSeparator());
                    err.println(warning);
                }
                manifest.put("analysis_status", status[0] == 0 ? "completed" : status[0] == 3 ? "skipped" : "failed");
            });
            if (status[0] == 0) out.println("Wrote " + Path.of(options.get("out"), "results", "members.tsv"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See pycistopic binarize --help.");
            return 2;
        }
    }
}
