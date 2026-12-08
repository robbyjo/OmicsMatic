/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Allocates the observed read-to-model relationships emitted by IsoQuant 3.5.0. */
final class IsoquantModelCounts {
    private IsoquantModelCounts() {}
    private record Read(String scope, String id) {}

    private interface Edge { void visit(Read read, String transcript) throws IOException; }

    private static boolean scan(Path input, Edge edge) throws IOException {
        try (var in = FollowupSupport.textReader(input)) {
            String header = in.readLine();
            boolean scoped = "#read_id\ttranscript_id\tscope".equals(header);
            if (!scoped && !"#read_id\ttranscript_id".equals(header))
                throw new IOException("Expected #read_id and transcript_id, optionally followed by scope");
            String line;
            long number = 1;
            long segment = 0;
            boolean atUnassignedTail = false;
            String segmentName = "0";
            while ((line = in.readLine()) != null) {
                number++;
                String[] fields = line.split("\t", -1);
                if (fields.length != (scoped ? 3 : 2) || fields[0].isBlank() || fields[1].isBlank()
                        || (scoped && fields[2].isBlank()))
                    throw new IOException("Malformed read-to-model mapping at line " + number);
                // Each original construction block ends with its zero-assignment rows, if any.
                if (!scoped && atUnassignedTail && !fields[1].equals("*")) segmentName = Long.toString(++segment);
                atUnassignedTail = fields[1].equals("*");
                edge.visit(new Read(scoped ? fields[2] : segmentName, fields[0]), fields[1]);
            }
            return scoped;
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path input = SpageCli.input(options, "mapping", manifest);
        String strategy = options.getOrDefault("strategy", "unique_only");
        boolean useAmbiguous = switch (strategy) {
            case "with_ambiguous", "all" -> true;
            case "unique_only", "unique_splicing_consistent", "unique_inconsistent" -> false;
            default -> throw new IOException("Unknown model counting strategy " + strategy);
        };
        Map<Read,Integer> degrees = new HashMap<>();
        var counts = new TreeMap<String,Double>();
        long[] unassigned = {0};
        boolean scoped = scan(input, (read, transcript) -> {
            if (transcript.equals("*")) {
                // Exactly one printed star per unassigned read per constructor, even for a reused ID.
                unassigned[0]++;
                return;
            }
            degrees.merge(read, 1, Math::addExact);
            counts.putIfAbsent(transcript, 0.0);
        });
        // The original counter adds unique assignments before forwarding any ambiguous edges.
        scan(input, (read, transcript) -> {
            if (!transcript.equals("*") && degrees.get(read) == 1) counts.merge(transcript, 1.0, Double::sum);
        });
        if (useAmbiguous) scan(input, (read, transcript) -> {
            if (transcript.equals("*")) return;
            int degree = degrees.get(read);
            if (degree > 1) counts.merge(transcript, 1.0 / degree, Double::sum);
        });
        long ambiguous = degrees.values().stream().filter(n -> n > 1).count();
        long usable = degrees.size() + unassigned[0];
        if (options.containsKey("check-counts")) {
            checkCounts(SpageCli.input(options, "check-counts", manifest), counts, ambiguous, unassigned[0]);
        } else if (!scoped && ambiguous > 0) {
            warnings.add("The original mapping omits block IDs. Adjacent blocks without an unassigned tail can share a read ID. "
                    + "Verify feature counts with --check-counts or supply the source block in the scope column.");
        }
        Path table = dir.resolve("counts.tsv");
        try (var out = Files.newBufferedWriter(table)) {
            out.write("#feature_id\tcount\n");
            for (var feature : counts.entrySet())
                out.write(feature.getKey() + "\t" + IsoquantTpm.fixed(feature.getValue(), 2) + "\n");
        }
        Files.writeString(dir.resolve("counts.tsv.stats"), "__ambiguous\t" + ambiguous + "\n__no_feature\t"
                + unassigned[0] + "\n__not_aligned\t0\n__usable\t" + usable + "\n");
        manifest.put("model_count_strategy", strategy);
        manifest.put("allocation_scope", scoped ? "provided per-row construction block" : "source order, separating blocks after their unassigned tails");
        IsoquantTpm.convert(table, dir.resolve("tpm.tsv"), options.getOrDefault("normalization-method", "simple"),
                usable, false, manifest);
    }

    private static void checkCounts(Path original, Map<String,Double> counts, long ambiguous, long unassigned)
            throws IOException {
        Set<String> seen = new HashSet<>();
        try (var in = FollowupSupport.textReader(original)) {
            if (!"#feature_id\tcount".equals(in.readLine())) throw new IOException("Expected ungrouped original count table");
            String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || !seen.add(fields[0])) throw new IOException("Malformed or duplicate original count");
                String id = fields[0];
                String actual;
                if (id.equals("__ambiguous")) actual = Long.toString(ambiguous);
                else if (id.equals("__no_feature")) actual = Long.toString(unassigned);
                else if (id.equals("__not_aligned") || id.equals("__usable")) continue;
                else if (counts.containsKey(id)) actual = IsoquantTpm.fixed(counts.get(id), 2);
                else throw new IOException("Model from original counts missing from mapping: " + id);
                if (new BigDecimal(actual).compareTo(new BigDecimal(fields[1])) != 0)
                    throw new IOException("Original count differs for " + id + ". Verify strategy, original order and construction scopes");
            }
        }
        if (!seen.containsAll(counts.keySet())) throw new IOException("Additional mapping features absent from original counts");
    }
}
