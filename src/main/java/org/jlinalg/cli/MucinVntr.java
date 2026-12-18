/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;

/**
 * Descriptive comparison of the five printed MUC5AC VNTR words in P235 Note S1,
 * https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc1.pdf#page=2 .
 * Note S1 calls these 24-mers. Each printed literal contains 30 bases. This
 * counts all 30 and makes no inference about STREME settings or significance.
 *
 * <p>Inputs are UTF-8, optionally ending in .gz. The words TSV has header
 * {@code id<TAB>word}, one literal per line (ASCII spaces ignored, case
 * insensitive). The group TSV has header {@code id<TAB>group}, with one H3
 * or non-H3 label per FASTA first-token ID. IDs are unique within each file
 * and match {@code [A-Za-z0-9_][A-Za-z0-9_.:#|+-]*}. Supply one complete
 * intronic VNTR tract per FASTA record, A/C/G/T only, at least 30 bases.
 * Prevalence uses records, not windows or individuals, as its denominator.
 * The caller provides an empty staging directory and publishes it on success.
 */
final class MucinVntr {
    private static final int REPORTED_WIDTH = 24;
    private static final int LITERAL_WIDTH = 30;
    // SHA-256 of the sorted, uppercase literal list, LF after every word, no IDs.
    private static final String NOTE_S1 = "49e229f7771c6557a40c0be3abda94056bfb14ba0c5542c1f61df58825490bca";

    private MucinVntr() { }

    static long analyze(Path words, Path sequences, Path groups, Path out) throws IOException {
        Map<String, String> panel = readWords(words);
        if (!NOTE_S1.equals(digest(panel))) {
            throw new IOException("Word list differs from P235 Note S1. Supply all five printed 30-base words in their original orientation.");
        }
        Map<String, Comparison> results;
        try (Writer rows = Files.newBufferedWriter(out.resolve("sequences.tsv"), StandardOpenOption.CREATE_NEW)) {
            results = scan(panel, sequences, groups, rows);
        }
        long total = 0;
        try (Writer summary = Files.newBufferedWriter(out.resolve("summary.tsv"), StandardOpenOption.CREATE_NEW)) {
            summary.write("word_id\treported_width\tliteral_width\th3_n\th3_positive\th3_hits\th3_prevalence"
                    + "\tnon_h3_n\tnon_h3_positive\tnon_h3_hits\tnon_h3_prevalence\th3_exclusive\n");
            for (var entry : results.entrySet()) {
                Comparison c = entry.getValue();
                summary.write(entry.getKey() + "\t" + REPORTED_WIDTH + "\t" + LITERAL_WIDTH + "\t"
                        + c.h3.tsv() + "\t" + c.other.tsv() + "\t" + c.exclusive() + "\n");
                total = Math.addExact(total, Math.addExact(c.h3.hits, c.other.hits));
            }
        }
        return total;
    }

    static String digest(Map<String, String> panel) {
        try {
            MessageDigest sha = MessageDigest.getInstance("SHA-256");
            panel.values().stream().sorted().forEach(s -> sha.update((s + "\n").getBytes(StandardCharsets.US_ASCII)));
            return HexFormat.of().formatHex(sha.digest());
        } catch (NoSuchAlgorithmException e) {
            throw new AssertionError(e);
        }
    }

    private static Map<String, String> table(Path path, String field) throws IOException {
        Map<String, String> values = new LinkedHashMap<>();
        try (BufferedReader reader = FollowupSupport.textReader(path)) {
            if (!("id\t" + field).equals(reader.readLine())) {
                throw new IOException("Expected TSV header id<TAB>" + field + " in " + path);
            }
            int number = 1;
            for (String line; (line = reader.readLine()) != null; ) {
                number++;
                String[] pair = line.split("\t", -1);
                if (pair.length != 2 || !pair[0].matches("[A-Za-z0-9_][A-Za-z0-9_.:#|+-]*")
                        || values.putIfAbsent(pair[0], pair[1]) != null) {
                    throw new IOException("Expected a unique valid ID and one " + field + " at " + path + ":" + number);
                }
            }
        }
        return values;
    }

    static Map<String, String> readWords(Path words) throws IOException {
        Map<String, String> panel = table(words, "word");
        panel.replaceAll((id, word) -> word.replace(" ", "").toUpperCase(Locale.ROOT));
        if (panel.size() != 5 || new HashSet<>(panel.values()).size() != 5
                || panel.values().stream().anyMatch(w -> w.length() != LITERAL_WIDTH || !w.matches("[ACGT]+"))) {
            throw new IOException("Supply exactly five distinct 30-base A/C/G/T words from P235 Note S1, without truncation.");
        }
        return panel;
    }

    static final class Group {
        long n;
        long positive;
        long hits;

        void add(long count) {
            n++;
            if (count > 0) positive++;
            hits = Math.addExact(hits, count);
        }

        String tsv() {
            return n + "\t" + positive + "\t" + hits + "\t" + ((double) positive / n);
        }
    }

    static final class Comparison {
        final Group h3 = new Group();
        final Group other = new Group();

        String exclusive() {
            if (other.positive > 0) return "FALSE";
            return h3.positive > 0 ? "TRUE" : "NOT_OBSERVED";
        }
    }

    // Keep only the current tract. Removing each ID enforces a one-to-one mapping.
    static Map<String, Comparison> scan(Map<String, String> panel, Path sequences, Path groups, Writer rows)
            throws IOException {
        Map<String, String> labels = table(groups, "group");
        if (!new HashSet<>(labels.values()).equals(java.util.Set.of("H3", "non-H3"))) {
            throw new IOException("Provide both H3 and non-H3 records and use only these two exact labels.");
        }
        Map<String, Comparison> results = new LinkedHashMap<>();
        panel.keySet().forEach(id -> results.put(id, new Comparison()));
        rows.write("id\tgroup\tword_id\tlength\twindows\tforward\treverse\thits\tpresent\n");
        try (BufferedReader reader = FollowupSupport.textReader(sequences)) {
            String id = null;
            StringBuilder tract = new StringBuilder();
            for (String line; (line = reader.readLine()) != null; ) {
                if (line.startsWith(">")) {
                    if (id != null) record(id, tract.toString(), labels, panel, results, rows);
                    id = line.substring(1).strip().split("\\s+", 2)[0];
                    if (!labels.containsKey(id)) throw new IOException("Unknown, empty or repeated FASTA ID: " + id);
                    tract.setLength(0);
                } else {
                    if (id == null || !line.matches("[ACGTacgt]+")) {
                        throw new IOException("Expected a FASTA header followed by unambiguous A/C/G/T sequence lines.");
                    }
                    tract.append(line.toUpperCase(Locale.ROOT));
                }
            }
            if (id != null) record(id, tract.toString(), labels, panel, results, rows);
        }
        if (!labels.isEmpty()) throw new IOException("Missing FASTA record for group ID " + labels.keySet().iterator().next());
        return results;
    }

    private static void record(String id, String tract, Map<String, String> labels, Map<String, String> panel,
                               Map<String, Comparison> results, Writer rows) throws IOException {
        if (tract.length() < LITERAL_WIDTH) throw new IOException("Supply at least 30 VNTR bases for " + id);
        String group = labels.remove(id);
        for (var entry : panel.entrySet()) {
            String word = entry.getValue();
            String reverse = reverseComplement(word);
            int forwardCount = overlaps(tract, word);
            int reverseCount = word.equals(reverse) ? 0 : overlaps(tract, reverse);
            long hits = (long) forwardCount + reverseCount;
            Comparison comparison = results.get(entry.getKey());
            (group.equals("H3") ? comparison.h3 : comparison.other).add(hits);
            rows.write(id + "\t" + group + "\t" + entry.getKey() + "\t" + tract.length() + "\t"
                    + (tract.length() - word.length() + 1) + "\t" + forwardCount + "\t" + reverseCount
                    + "\t" + hits + "\t" + (hits > 0 ? 1 : 0) + "\n");
        }
    }

    private static int overlaps(String tract, String word) {
        int count = 0;
        for (int i = tract.indexOf(word); i >= 0; i = tract.indexOf(word, i + 1)) count++;
        return count;
    }

    private static String reverseComplement(String word) {
        StringBuilder reverse = new StringBuilder(word.length());
        for (int i = word.length() - 1; i >= 0; i--) reverse.append("TGCA".charAt("ACGT".indexOf(word.charAt(i))));
        return reverse.toString();
    }
}
