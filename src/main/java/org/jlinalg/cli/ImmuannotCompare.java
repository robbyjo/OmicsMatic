/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;

/**
 * P247 locityper-bench ed5c5b4 hla/accuracy.py, without --avail or --loo.
 * Input is the converted assembly table and T1K's scored predictions, one row
 * per gene and sample. Preserve raw tokens and copy order. Profiles are limited
 * to 16 copies per side, numeric IPD fields, terminal NLQ or star suffixes,
 * :new, pipe alternatives and a slash in the last HLA field. Mixing slash
 * and pipe syntax in one copy is unsupported. Missing, haploid and unknown
 * values each score as four nulls. An absent input row is a separate case.
 */
final class ImmuannotCompare {
    private static final int MAX_COPIES = 16;
    private static final String BASE_HEADER = "gene\tsample\talleles1\talleles2";
    private static final String PRED_HEADER = "gene\tsample\talleles";
    private static final String MISSING = "<MISSING>";
    private static final String ABSENT = "<INPUT_MISSING>";
    private static final int NULL = -1;

    private ImmuannotCompare() {}

    /** Pairs count distinct gene/sample keys. Unpaired copies include one-sided input keys. */
    record Stats(int rows, int pairs, int sharedPairs, int unpairedCopies) {}

    private record Key(String gene, String sample) implements Comparable<Key> {
        @Override public int compareTo(Key other) {
            int order = gene.compareTo(other.gene);
            return order == 0 ? sample.compareTo(other.sample) : order;
        }
    }

    private record Copy(String raw, String quality, List<int[]> options) {}

    private static IOException invalid(boolean base, long line, String detail) {
        return new IOException((base ? "Immuannot baseline" : "T1K predictions") + " line " + line + ". " + detail);
    }

    // A short KIR series retains three fields, padded with nulls. HLA stops at :new.
    private static int[] fields(String allele) {
        if (allele.length() < 2) throw new NumberFormatException("Short allele series.");
        if (allele.endsWith("*")) allele = allele.substring(0, allele.length() - 1);
        if (allele.indexOf(':') < 0) {
            int n = allele.length();
            int first = Integer.parseInt(allele.substring(0, Math.min(3, n)));
            int second = n > 3 ? Integer.parseInt(allele.substring(3, Math.min(5, n))) : NULL;
            int third = n > 5 ? Integer.parseInt(allele.substring(5).replaceFirst("[NLQ]$", "")) : NULL;
            return new int[]{first, second, third};
        }
        String[] parts = allele.split(":", -1);
        int[] ids = new int[parts.length];
        for (int i = 0; i < parts.length; ++i) {
            String token = parts[i].replaceFirst("[NLQ]$", "");
            if (token.equals("new")) return Arrays.copyOf(ids, i);
            ids[i] = Integer.parseInt(token);
        }
        return ids;
    }

    private static Copy parse(String value, String quality, boolean base, long line) throws IOException {
        if (value.equals(ABSENT) || !T1kEvaluation.allele(value, base))
            throw invalid(base, line, "Invalid allele or input-only placeholder.");
        if (value.startsWith("<"))
            return new Copy(value, quality, List.of(new int[]{NULL, NULL, NULL, NULL}));
        var options = new ArrayList<int[]>();
        try {
            if (value.contains("/")) {
                int boundary = value.lastIndexOf(':') + 1;
                String prefix = value.substring(0, boundary);
                for (String end : value.substring(boundary).split("/", -1)) options.add(fields(prefix + end));
            } else {
                for (String allele : value.split("\\|", -1)) options.add(fields(allele));
            }
        } catch (NumberFormatException e) {
            throw invalid(base, line, "Check IPD field lengths, decimal numbers and terminal suffixes.");
        }
        return new Copy(value, quality, options);
    }

    private static Map<Key,List<Copy>> load(Path path, boolean base) throws IOException {
        var rows = new TreeMap<Key,List<Copy>>();
        try (var reader = FollowupSupport.textReader(path)) {
            boolean header = false;
            long line = 0;
            for (String text; (text = reader.readLine()) != null;) {
                ++line;
                if (text.startsWith("#")) continue;
                if (!header) {
                    if (!text.equals(base ? BASE_HEADER : PRED_HEADER))
                        throw invalid(base, line, "Expected the original converted table header.");
                    header = true;
                    continue;
                }
                String[] f = text.split("\t", -1);
                if (f.length != 4 || !T1kEvaluation.identifiers(f[0], f[1], base))
                    throw invalid(base, line, "Expected a gene, sample and two tab-separated allele columns.");
                var key = new Key(f[0], f[1]);
                if (rows.containsKey(key)) throw invalid(base, line, "Duplicate gene/sample row.");
                var copies = new ArrayList<Copy>();
                for (int i = 2; i < f.length; ++i) {
                    String cell = f[i], quality = null;
                    if (!base) {
                        int space = cell.indexOf(' ');
                        if (space <= 0 || !T1kEvaluation.quality(cell.substring(space + 1)))
                            throw invalid(false, line, "Each T1K slot requires an integer quality.");
                        quality = cell.substring(space + 1);
                        cell = cell.substring(0, space);
                    }
                    for (String value : cell.split(";", -1)) {
                        if (copies.size() == MAX_COPIES)
                            throw invalid(base, line, "At most 16 copies per gene/sample are supported.");
                        copies.add(parse(value, quality, base, line));
                    }
                }
                rows.put(key, copies);
            }
            if (!header) throw invalid(base, line, "Missing converted table header.");
        }
        return rows;
    }

    private record Match(int correct, int length) {}

    private static Match match(Copy base, Copy prediction) {
        int best = -1, length = 0;
        for (int[] left : base.options) {
            for (int[] right : prediction.options) {
                int shared = 0;
                while (shared < Math.min(left.length, right.length) && left[shared] == right[shared]) ++shared;
                if (shared > best) {
                    best = shared;
                    length = left.length;
                } else if (shared == best && length != left.length) {
                    // Python's option set has no guaranteed order. Never choose a denominator arbitrarily.
                    length = -1;
                }
            }
        }
        return new Match(best, length);
    }

    /**
     * The source permutes the longer list (baseline on ties), in input-index order.
     * Maximize summed matched fields, then take the lexicographically first optimal
     * permutation. Unmatched trailing copies retain their original relative order.
     */
    private static final class Assignment {
        private final boolean permuteBase;
        private final int longer, shorter;
        private final Match[][] scores;
        private final int[] memo;

        Assignment(List<Copy> base, List<Copy> pred) {
            permuteBase = base.size() >= pred.size();
            longer = Math.max(base.size(), pred.size());
            shorter = Math.min(base.size(), pred.size());
            scores = new Match[shorter][longer];
            for (int i = 0; i < shorter; ++i) {
                for (int j = 0; j < longer; ++j)
                    scores[i][j] = match(base.get(permuteBase ? j : i), pred.get(permuteBase ? i : j));
            }
            memo = new int[shorter == 0 ? 1 : 1 << longer];
            Arrays.fill(memo, -1);
        }

        private int best(int used) {
            int i = Integer.bitCount(used);
            if (i >= shorter) return 0;
            if (memo[used] < 0) {
                int total = 0;
                for (int j = 0; j < longer; ++j) {
                    int bit = 1 << j;
                    if ((bit & used) == 0)
                        total = Math.max(total, scores[i][j].correct + best(used | bit));
                }
                memo[used] = total;
            }
            return memo[used];
        }

        private int choose(int i, int used) {
            int target = best(used);
            for (int j = 0; j < longer; ++j) {
                int bit = 1 << j;
                if ((bit & used) == 0 && (i >= shorter || target == scores[i][j].correct + best(used | bit)))
                    return j;
            }
            throw new IllegalStateException("Inconsistent allele assignment.");
        }

        void write(Key key, List<Copy> base, List<Copy> pred, BufferedWriter out) throws IOException {
            int used = 0;
            for (int i = 0; i < longer; ++i) {
                int j = choose(i, used);
                used |= 1 << j;
                int left = permuteBase ? j : i;
                int right = permuteBase ? i : j;
                String baseText = left < base.size() ? base.get(left).raw : base.isEmpty() ? ABSENT : MISSING;
                String predText = right < pred.size() ? pred.get(right).raw : pred.isEmpty() ? ABSENT : MISSING;
                String quality = right < pred.size() ? pred.get(right).quality : "0";
                String acc = "0\tnan";
                if (i < shorter) {
                    var result = scores[i][j];
                    if (result.length < 0)
                        throw new IOException("Tied best options have different baseline lengths. Resolve the ambiguous baseline before scoring.");
                    acc = result.correct + "\t" + result.length;
                }
                out.write(key.gene + "\t" + key.sample + "\t" + baseText + "\t" + predText + "\t"
                        + quality + "\t" + acc + "\tNA\n");
            }
        }
    }

    static Stats compare(Path baseline, Path predictions, Path output) throws IOException {
        var truth = load(baseline, true);
        var calls = load(predictions, false);
        var keys = new TreeSet<>(truth.keySet());
        keys.addAll(calls.keySet());
        int rows = 0, shared = 0, unpaired = 0;
        var writer = Files.newBufferedWriter(output, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        try (writer) {
            writer.write(T1kEvaluation.HEADER + "\n");
            for (Key key : keys) {
                var base = truth.getOrDefault(key, List.of());
                var pred = calls.getOrDefault(key, List.of());
                var assignment = new Assignment(base, pred);
                if (assignment.shorter != 0) ++shared;
                rows = Math.addExact(rows, assignment.longer);
                unpaired = Math.addExact(unpaired, assignment.longer - assignment.shorter);
                assignment.write(key, base, pred, writer);
            }
        } catch (IOException | RuntimeException failure) {
            try { Files.deleteIfExists(output); }
            catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            throw failure;
        }
        return new Stats(rows, keys.size(), shared, unpaired);
    }
}
