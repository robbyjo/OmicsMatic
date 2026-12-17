/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/** MILTON takes the union of rank-one predictors across balanced BorutaPy fits. */
final class BorutaUnion {
    private BorutaUnion() {}

    private record Ranking(int rank, boolean support, boolean weak) {}

    static void accept(Path temp, Path dir, List<String> features, int repeats, boolean includeRankTwo,
                       Set<String> preserved, List<String> warnings) throws IOException {
        int p = features.size();
        Set<String> names = new HashSet<>(features);
        if (repeats < 1 || repeats > 100 || p == 0 || names.size() != p
                || features.stream().anyMatch(name -> name == null || name.isBlank()))
            throw new IOException("Supply distinct predictors and 1 to 100 Boruta iterations");
        if (!names.containsAll(preserved))
            throw new IOException("Choose preserved predictors from the training table");
        if (includeRankTwo)
            warnings.add("Rank two can include rejected predictors when an iteration has no weak support. "
                    + "Inspect the weak column in ranks.tsv or repeat with confirmed predictors only.");

        int[] confirmed = new int[p], rankTwo = new int[p], weak = new int[p];
        try (var in = Files.newBufferedReader(temp.resolve("ranks.tsv"));
             var out = VariantScoreAnalysis.output(temp, "checked-ranks.tsv",
                     "iteration", "feature", "rank", "support", "weak")) {
            if (!"iteration\tfeature\trank\tsupport\tweak".equals(in.readLine()))
                throw new IOException("Unexpected BorutaPy ranking header");
            for (int run = 1; run <= repeats; run++) {
                int rejected = 0, min = Integer.MAX_VALUE, max = 0;
                int totalWeak = 0, supportedWeak = 0;
                for (int i = 0; i < p; i++) {
                    Ranking row = read(in, run, i + 1, p);
                    if (row.rank == 1) confirmed[i]++;
                    if (row.rank == 2) rankTwo[i]++;
                    if (row.weak) {
                        weak[i]++;
                        totalWeak++;
                        if (row.support) supportedWeak++;
                    } else if (row.rank > 1) {
                        rejected++;
                        min = Math.min(min, row.rank);
                        max = Math.max(max, row.rank);
                    }
                    out.printRecord(run, features.get(i), row.rank, row.support, row.weak);
                }
                // BorutaPy sets every support flag when there are no rejected predictors.
                if (supportedWeak != (rejected == 0 ? totalWeak : 0))
                    throw new IOException("Inconsistent weak support in BorutaPy iteration " + run);
                int first = totalWeak == 0 ? 2 : 3;
                if (rejected > 0 && (min != first || max - first >= rejected))
                    throw new IOException("Inconsistent rejected ranks in BorutaPy iteration " + run);
            }
            if (in.readLine() != null) throw new IOException("Extra BorutaPy ranking rows");
        }

        boolean selectedNew = false;
        try (var out = VariantScoreAnalysis.output(temp, "checked-features.tsv",
                "feature", "confirmed_runs", "rank_two_runs", "weak_runs", "preserved", "selected")) {
            for (int i = 0; i < p; i++) {
                boolean keep = preserved.contains(features.get(i));
                boolean selected = keep || confirmed[i] > 0 || (includeRankTwo && rankTwo[i] > 0);
                if (selected && !keep) selectedNew = true;
                out.printRecord(features.get(i), confirmed[i], rankTwo[i], weak[i], keep, selected);
            }
        }
        if (!selectedNew)
            throw new IOException("Boruta selected no predictor beyond the preserved set. "
                    + "Check the predictors, selection cohorts and run limit before fitting a downstream model");
        Files.move(temp.resolve("checked-ranks.tsv"), dir.resolve("ranks.tsv"));
        Files.move(temp.resolve("checked-features.tsv"), dir.resolve("features.tsv"));
    }

    private static Ranking read(BufferedReader in, int run, int index, int count) throws IOException {
        String line = in.readLine();
        String alias = "X" + index;
        if (line == null) throw new IOException("Missing BorutaPy iteration " + run + " for " + alias);
        String[] fields = line.split("\t", -1);
        if (fields.length != 5 || !fields[0].equals(Integer.toString(run)) || !fields[1].equals(alias))
            throw new IOException("Expected ordered BorutaPy iteration " + run + " for " + alias);
        int rank;
        try {
            rank = Integer.parseInt(fields[2]);
        } catch (NumberFormatException e) {
            throw new IOException("Invalid BorutaPy rank for " + alias + " at iteration " + run, e);
        }
        if (rank < 1 || rank > count + 2L || !fields[2].equals(Integer.toString(rank)))
            throw new IOException("Out-of-range or malformed BorutaPy rank for " + alias + " at iteration " + run);
        boolean support = flag(fields[3]), weak = flag(fields[4]);
        if (weak ? rank != 2 : support != (rank == 1))
            throw new IOException("Inconsistent rank and support for " + alias + " at iteration " + run);
        return new Ranking(rank, support, weak);
    }

    private static boolean flag(String value) throws IOException {
        return switch (value) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Expected lowercase true or false in BorutaPy support flags");
        };
    }
}
