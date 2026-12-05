/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.*;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;
import org.yaml.snakeyaml.error.YAMLException;

/** Read verified score bundles produced by either DeepRVAT scoring entry point. */
final class SeakDeepRvat {
    private SeakDeepRvat() {}
    static void bind(Path supplied, Path work, Map<String,Path> inputs, Map<Path,String> digests,
                     Map<String,Object> metadata) throws IOException {
        Path results = Files.isDirectory(supplied.resolve("results")) ? supplied.resolve("results") : supplied;
        Path json = results.resolve("run.json");
        if (Files.isRegularFile(json)) {
            digests.put(json, FollowupSupport.hash(json));
            Map<?,?> run = RegenieRuntime.object(json);
            if (!(run.get("outputs_sha256") instanceof Map<?,?> hashes) || !"score".equals(run.get("operation"))
                    || !Set.of("completed","completed-with-warnings").contains(String.valueOf(run.get("status"))))
                throw new IOException("Select a completed DeepRVAT score run, including run.json and its score matrix.");
            for (String name : List.of("mean-burden.npy", "samples.tsv", "genes.tsv"))
                verified(results.resolve(name), hashes.get(name), digests);
            metadata.put("deeprvat_grouping", String.valueOf(run.get("grouping")));
            inputs.put("deeprvat", results);
            return;
        }
        Path table = results.resolve("burdens.tsv"), manifest = results.resolveSibling("manifest.yaml");
        if (!Files.isRegularFile(table) || !Files.isRegularFile(manifest))
            throw new SeakCli.Unavailable("Restore the DeepRVAT score results and their run.json or native manifest.yaml.");
        digests.put(manifest, FollowupSupport.hash(manifest));
        if (Files.size(manifest) > 16L * 1024 * 1024) throw new IOException("Oversized DeepRVAT native manifest.");
        LoaderOptions load = new LoaderOptions();
        load.setAllowDuplicateKeys(false);
        load.setMaxAliasesForCollections(0);
        Object parsed;
        try { parsed = new Yaml(new SafeConstructor(load)).load(Files.readString(manifest)); }
        catch (YAMLException e) { throw new IOException("Invalid DeepRVAT native manifest.", e); }
        if (!(parsed instanceof Map<?,?> run)
                || !"native-java-deeprvat-1.0.0-published-ensemble".equals(run.get("implementation"))
                || !Set.of("completed","completed-with-warnings").contains(String.valueOf(run.get("analysis_status")))
                || !(run.get("output_sha256") instanceof Map<?,?> hashes)
                || !(run.get("sample_count") instanceof Number n) || !(run.get("gene_count") instanceof Number g))
            throw new IOException("Select a completed DeepRVAT score-native run.");
        Object expected = hashes.get("results/burdens.tsv");
        if (expected == null) expected = hashes.get("results\\burdens.tsv");
        verified(table, expected, digests);
        Path wide = work.resolve("gene-scores.tsv");
        String grouping = String.valueOf(run.get("grouping"));
        transpose(table, wide, n.longValue(), g.longValue(), grouping);
        metadata.put("deeprvat_grouping", grouping);
        metadata.put("prepared_score_table_sha256", FollowupSupport.hash(wide));
        inputs.put("scores", wide);
    }

    private static void verified(Path file, Object hash, Map<Path,String> digests) throws IOException {
        if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS)) throw new SeakCli.Unavailable("Restore the DeepRVAT score output " + file);
        String actual = FollowupSupport.hash(file);
        if (!actual.equals(hash)) throw new IOException("DeepRVAT checksum mismatch. Restore the original " + file.getFileName());
        digests.put(file, actual);
    }

    static void transpose(Path input, Path output, long samples, long genes, String grouping) throws IOException {
        if (samples <= 0 || genes <= 0 || !Set.of("source","individual").contains(grouping)) throw new IOException("Invalid DeepRVAT axes or grouping.");
        var seen = new HashSet<String>();
        var names = new ArrayList<String>();
        var row = new ArrayList<String>();
        try (var reader = Files.newBufferedReader(input); var out = Files.newBufferedWriter(output)) {
            var header = new ArrayList<>(List.of("sample_id","gene_id"));
            for (int i = 0; i < 30; i++) header.add((grouping.equals("source") ? "repeat_" : "checkpoint_") + i);
            header.add("mean");
            String line = reader.readLine();
            if (line == null || !DelimitedData.parse(line, '\t', 1, input).equals(header))
                throw new IOException("Unexpected DeepRVAT native score header.");
            String sample = null;
            long number = 1;
            while ((line = reader.readLine()) != null) {
                List<String> fields = DelimitedData.parse(line, '\t', ++number, input);
                if (fields.size() != header.size()) throw new IOException("Invalid DeepRVAT score row " + number);
                String id = fields.get(0), gene = fields.get(1);
                if (!id.equals(sample)) {
                    if (sample != null) writeSample(out, row, names, seen.size() == 1, genes);
                    if (id.isBlank() || !seen.add(id)) throw new IOException("Missing or noncontiguous sample ID in DeepRVAT results.");
                    sample = id;
                    row.clear();
                    row.add(id);
                }
                if (seen.size() == 1) names.add(gene);
                else if (row.size() > names.size() || !names.get(row.size() - 1).equals(gene))
                    throw new IOException("DeepRVAT gene order differs between samples.");
                row.add(fields.get(fields.size() - 1));
            }
            if (sample != null) writeSample(out, row, names, seen.size() == 1, genes);
            if (seen.size() != samples) throw new IOException("DeepRVAT sample count differs from the native manifest.");
        }
    }

    private static void writeSample(BufferedWriter out, List<String> row, List<String> names,
                                    boolean first, long count) throws IOException {
        if (row.size() - 1L != count) throw new IOException("DeepRVAT gene count differs from the native manifest.");
        if (first) {
            if (names.stream().anyMatch(String::isBlank) || names.contains("sample_id") || new HashSet<>(names).size() != names.size())
                throw new IOException("Invalid or duplicate DeepRVAT gene ID.");
            var header = new ArrayList<String>();
            header.add("sample_id");
            header.addAll(names);
            FollowupSupport.row(out, header.toArray(String[]::new));
        }
        FollowupSupport.row(out, row.toArray(String[]::new));
    }
}
