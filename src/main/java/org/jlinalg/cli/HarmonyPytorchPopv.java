/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Voting step of the paper's CPU classifier on the stored reference-neighbour graph. */
final class HarmonyPytorchPopv {
    private HarmonyPytorchPopv() {}
    private static final int VOTERS = 5;
    private record Neighbor(int label, double distance) {}

    static void run(Map<String,String> opt, Path dir, Map<String,Object> manifest) throws IOException {
        var levels = MilopyTable.axis(GgdistData.file(opt,"levels",manifest),"label");
        if (levels.isEmpty()) throw new IOException("Supply the ordered training category levels in --levels");
        Map<String,Integer> code = new HashMap<>();
        for (int i=0; i<levels.size(); i++) code.put(levels.get(i),i);
        Map<String,Integer> reference = new HashMap<>();
        try (var table = MilopyTable.open(GgdistData.file(opt,"reference",manifest))) {
            int cell = table.column("cell"), label = table.column("label");
            for (CSVRecord row; (row=table.next())!=null;) {
                Integer category = code.get(row.get(label));
                if (category==null) throw new IOException("Reference label is absent from --levels: " + row.get(label));
                String id = row.get(cell);
                if (id.isEmpty() || reference.putIfAbsent(id,category)!=null) throw new IOException("Empty or duplicate reference cell " + id);
            }
        }
        boolean weighted = switch (opt.getOrDefault("weights","uniform")) {
            case "uniform" -> false;
            case "distance" -> true;
            default -> throw new IllegalArgumentException("Select --weights uniform or distance");
        };
        Map<String,Double> probabilities = new HashMap<>();
        boolean separate = opt.containsKey("probability-neighbors");
        if (separate) {
            Path probabilityFile = GgdistData.file(opt, "probability-neighbors", manifest);
            readVotes(probabilityFile, reference, levels.size(), weighted,
                    (cell, vote) -> probabilities.put(cell, vote.confidence()));
        }
        int queries;
        try (var out = VariantScoreAnalysis.output(dir, "predictions.tsv", "cell", "prediction", "probability")) {
            queries = readVotes(GgdistData.file(opt, "neighbors", manifest), reference, levels.size(), weighted,
                    (cell, vote) -> {
                        Double confidence = separate ? probabilities.remove(cell) : Double.valueOf(vote.confidence());
                        if (confidence == null) throw new IOException("Missing query " + cell + " in --probability-neighbors");
                        out.printRecord(cell, levels.get(vote.winner()), confidence);
                    });
            if (!probabilities.isEmpty())
                throw new IOException("Extra query " + probabilities.keySet().iterator().next() + " in --probability-neighbors");
        }
        manifest.put("study", "P093");
        manifest.put("popv_commit", "47b42f52e303d97e9bf16ba19787851cf44e1dc5");
        manifest.put("query_cells", queries);
        manifest.put("reference_cells", reference.size());
        manifest.put("voting_neighbors", VOTERS);
        manifest.put("weights", weighted ? "distance" : "uniform");
        manifest.put("separate_probability_neighbors", separate);
    }

    private record Vote(int winner, double confidence) {}

    @FunctionalInterface
    private interface VoteConsumer {
        void accept(String cell, Vote vote) throws IOException;
    }

    private static int readVotes(Path file, Map<String,Integer> reference, int categoryCount,
                                 boolean weighted, VoteConsumer consumer) throws IOException {
        Set<String> completed = new HashSet<>(), seen = new HashSet<>();
        List<Neighbor> group = new ArrayList<>();
        try (var in = MilopyTable.open(file)) {
            int cell = in.column("cell"), ref = in.column("reference_cell"), dist = in.column("distance");
            String current = null;
            for (CSVRecord row; (row = in.next()) != null;) {
                String id = row.get(cell);
                if (id.isEmpty()) throw new IOException("Missing query cell identifier");
                if (!id.equals(current)) {
                    if (current != null) consumer.accept(current, vote(current, group, categoryCount, weighted));
                    if (!completed.add(id)) throw new IOException("Group all neighbor rows for each cell together: " + id);
                    group.clear();
                    seen.clear();
                    current = id;
                }
                String target = row.get(ref);
                Integer category = reference.get(target);
                double distance = GgdistData.number(row.get(dist));
                if (category == null) throw new IOException("Unknown reference cell " + target + " for " + id);
                if (!seen.add(target)) throw new IOException("Repeated reference " + target + " for query " + id);
                if (!Double.isFinite(distance) || distance < 0) throw new IOException("Supply finite nonnegative distances for " + id);
                group.add(new Neighbor(category, distance));
            }
            if (current == null) throw new IOException("No query neighborhoods in " + file.getFileName());
            consumer.accept(current, vote(current, group, categoryCount, weighted));
        }
        return completed.size();
    }

    private static Vote vote(String id, List<Neighbor> neighbors, int categoryCount, boolean weighted) throws IOException {
        if (neighbors.size()<VOTERS) throw new IOException("Query " + id + " needs at least five stored reference neighbors");
        // A stable sort preserves the source sparse graph's ordering for tied distances.
        neighbors.sort(Comparator.comparingDouble(Neighbor::distance));
        boolean haveInfiniteWeight = weighted && Double.isInfinite(1.0/neighbors.get(0).distance());
        double[] scores=new double[categoryCount];
        double total=0;
        for (int i=0; i<VOTERS; i++) {
            Neighbor n=neighbors.get(i);
            double weight=weighted ? 1.0/n.distance() : 1.0;
            if (haveInfiniteWeight) weight=Double.isInfinite(weight) ? 1.0 : 0.0;
            scores[n.label()]+=weight;
            total+=weight;
        }
        int best=0;
        for (int i=1; i<scores.length; i++) if (scores[i]>scores[best]) best=i;
        return new Vote(best, scores[best]/total);
    }
}
