/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Checks the reported spans directly and hashes the intervening bases of each paired scaffold. */
final class PilonFastaCheck {
    private static final int BUFFER_SIZE = 16384;
    private PilonFastaCheck() {}
    private record Sequence(long length, long unchanged, byte[] digest) {}

    static String pilonName(String id) {
        String separator = id.contains("|") ? (id.endsWith("|") ? "" : "|") : "_";
        return id + separator + "pilon";
    }

    record Result(List<String> rows, long unreportedBases) {}
    private interface SpanSink {
        void accept(Cursor c, byte[] bases, int from, int length) throws IOException;
    }

    static Result compare(PilonChanges.Ledger ledger, Path draft, Path polished, Path differences) throws IOException {
        var oldSides = new HashMap<String,List<PilonChanges.Side>>();
        var newSides = new HashMap<String,List<PilonChanges.Side>>();
        for (var group : ledger.byDraft().entrySet()) {
            List<PilonChanges.Edit> edits = group.getValue();
            oldSides.put(group.getKey(), edits.stream().map(PilonChanges.Edit::oldSide).toList());
            newSides.put(edits.get(0).newSide().scaffold(), edits.stream().map(PilonChanges.Edit::newSide).toList());
        }
        var before = scan(draft, oldSides, null);
        var after = scan(polished, newSides, null);
        var extra = new LinkedHashMap<>(after);
        var matches = new LinkedHashMap<String,String>();
        var discrepancies = new LinkedHashMap<String,String>();
        for (var entry : before.entrySet()) {
            String id = entry.getKey();
            List<PilonChanges.Edit> edits = ledger.byDraft().getOrDefault(id, List.of());
            String target = edits.isEmpty() ? pilonName(id) : edits.get(0).newSide().scaffold();
            Sequence a = entry.getValue(), b = extra.remove(target);
            if (b == null) throw new IOException("Missing or multiply matched polished scaffold " + target + " for " + id);
            if (a.unchanged() != b.unchanged()) throw new IOException("Unreported length change on " + id + " and " + target);
            if (!Arrays.equals(a.digest(), b.digest())) {
                if (differences == null) throw new IOException("Bases outside reported changes disagree for " + id + " and " + target);
                discrepancies.put(target, id);
            }
            matches.put(id, target);
        }
        for (String id : extra.keySet()) if (!id.matches("pilon_novel_[0-9]{3,}")) throw new IOException("Unexpected polished scaffold " + id);
        Map<String,Long> counts = new HashMap<>();
        if (differences != null) {
            try (var report = Files.newBufferedWriter(differences)) {
                report.write("draft_id\tdraft_pos1\tdraft_base\tpolished_id\tpolished_pos1\tpolished_base\n");
                if (!discrepancies.isEmpty()) {
                    Path tmp = Files.createTempFile(differences.toAbsolutePath().getParent(), ".pilon-unchanged-", ".bin");
                    try (var spool = new RandomAccessFile(tmp.toFile(), "rw")) {
                        locate(ledger, draft, polished, oldSides, newSides, discrepancies, spool, report, counts);
                    } finally { Files.deleteIfExists(tmp); }
                }
            }
        }
        var rows = new ArrayList<String>();
        for (var match : matches.entrySet()) {
            String id = match.getKey(), target = match.getValue();
            Sequence a = before.get(id), b = after.get(target);
            long missing = counts.getOrDefault(id, 0L);
            String status = missing == 0 ? "verified" : "unreported_differences";
            rows.add(id + "\t" + target + "\t" + status + "\t" + a.length() + "\t" + b.length() + "\t"
                    + oldSides.getOrDefault(id, List.of()).size() + "\t" + (a.unchanged() - missing));
        }
        for (var entry : extra.entrySet()) rows.add("NA\t" + entry.getKey() + "\toutput_only_novel\tNA\t" + entry.getValue().length() + "\tNA\tNA");
        return new Result(rows, counts.values().stream().mapToLong(Long::longValue).sum());
    }

    /** Spool only discordant scaffolds, preserving support for arbitrarily ordered FASTAs and gzip inputs. */
    private static void locate(PilonChanges.Ledger ledger, Path draft, Path polished, Map<String,List<PilonChanges.Side>> oldSides,
                               Map<String,List<PilonChanges.Side>> newSides, Map<String,String> discrepancies, RandomAccessFile spool,
                               BufferedWriter report, Map<String,Long> counts) throws IOException {
        var selected = Set.copyOf(discrepancies.values());
        var offsets = new HashMap<String,Long>();
        scan(draft, oldSides, (cursor, bases, start, length) -> {
            if (selected.contains(cursor.id)) {
                offsets.putIfAbsent(cursor.id, spool.getFilePointer());
                spool.write(bases, start, length);
            }
        });
        byte[] old = new byte[BUFFER_SIZE];
        scan(polished, newSides, (cursor, bases, start, length) -> {
            String id = discrepancies.get(cursor.id);
            if (id == null) return;
            spool.seek(offsets.get(id) + cursor.unchangedBases);
            spool.readFully(old, 0, length);
            long offset = 0;
            if (cursor.index > 0) {
                PilonChanges.Edit previous = ledger.byDraft().get(id).get(cursor.index - 1);
                offset = previous.newSide().end() - previous.oldSide().end();
            }
            for (int k = 0; k < length; k++) {
                if (bases[start+k] == old[k]) continue;
                long pos1 = cursor.position + k + 1;
                report.write(id + "\t" + (pos1 - offset) + "\t" + (char) old[k] + "\t" + cursor.id + "\t"
                        + pos1 + "\t" + (char) bases[start+k] + "\n");
                counts.merge(id, 1L, Long::sum);
            }
        });
        if (!counts.keySet().equals(selected)) throw new IOException("FASTA changed during discrepancy readback");
    }

    private static final class Cursor {
        final String id;
        final List<PilonChanges.Side> spans;
        final MessageDigest unchanged;
        final SpanSink sink;
        int index;
        long position, unchangedBases;
        Cursor(String id, List<PilonChanges.Side> spans, SpanSink sink) {
            this.sink = sink;
            this.id = id;
            this.spans = spans;
            try { unchanged = MessageDigest.getInstance("SHA-256"); }
            catch (NoSuchAlgorithmException e) { throw new IllegalStateException(e); }
        }

        void bases(byte[] sequence, int count) throws IOException {
            int i = 0;
            while (i < count) {
                PilonChanges.Side next = index < spans.size() ? spans.get(index) : null;
                if (next == null || position < next.start()) {
                    int take = next == null ? count - i : (int) Math.min(count - i, next.start() - position);
                    if (sink != null) sink.accept(this, sequence, i, take);
                    unchanged.update(sequence, i, take);
                    i += take;
                    position += take;
                    unchangedBases += take;
                } else {
                    int take = (int) Math.min(count - i, next.end() - position);
                    for (int j = 0; j < take; j++) {
                        int k = (int) (position - next.start()) + j;
                        if (sequence[i + j] != Character.toUpperCase(next.allele().charAt(k)))
                            throw new IOException("FASTA allele mismatch at " + next.coordinate() + " (base " + (position + j + 1) + ")");
                    }
                    position += take;
                    i += take;
                    if (position == next.end()) index++;
                }
            }
        }

        void finish(Map<String,Sequence> seen) throws IOException {
            while (index < spans.size() && spans.get(index).start() == position && spans.get(index).allele().isEmpty()) index++;
            if (index < spans.size()) throw new IOException("Change extends beyond FASTA sequence at " + spans.get(index).coordinate());
            if (position == 0) throw new IOException("Empty FASTA sequence " + id);
            if (seen.putIfAbsent(id, new Sequence(position, unchangedBases, unchanged.digest())) != null)
                throw new IOException("Duplicate FASTA sequence ID " + id);
        }
    }

    private static Cursor open(StringBuilder header, Map<String,List<PilonChanges.Side>> spans, SpanSink sink) throws IOException {
        String text = header.toString().strip();
        if (text.isEmpty()) throw new IOException("Empty FASTA header");
        int end = 0;
        while (end < text.length() && !Character.isWhitespace(text.charAt(end))) end++;
        String id = text.substring(0, end);
        return new Cursor(id, spans.getOrDefault(id, List.of()), sink);
    }

    private static Map<String,Sequence> scan(Path path, Map<String,List<PilonChanges.Side>> spans, SpanSink sink) throws IOException {
        var seen = new LinkedHashMap<String,Sequence>();
        char[] input = new char[BUFFER_SIZE];
        byte[] sequence = new byte[input.length];
        var header = new StringBuilder();
        boolean lineStart = true, inHeader = false;
        Cursor cursor = null;
        try (var reader = FollowupSupport.textReader(path)) {
            for (int n; (n = reader.read(input)) >= 0;) {
                int used = 0;
                for (int i = 0; i < n; i++) {
                    char c = input[i];
                    if (c == '\r' || c == '\n') {
                        if (inHeader) { cursor = open(header, spans, sink); inHeader = false; }
                        lineStart = true;
                    } else if (lineStart && c == '>') {
                        if (cursor != null) { cursor.bases(sequence, used); cursor.finish(seen); used = 0; }
                        header.setLength(0);
                        inHeader = true;
                        lineStart = false;
                    } else if (inHeader) {
                        header.append(c);
                        lineStart = false;
                    } else {
                        if (cursor == null) throw new IOException("Sequence before the first FASTA header in " + path);
                        if (c >= 'a' && c <= 'z') c = (char) (c - 'a' + 'A');
                        if ("ACGTRYSWKMBDHVN".indexOf(c) < 0) throw new IOException("Invalid IUPAC FASTA base in " + cursor.id);
                        sequence[used++] = (byte) c;
                        lineStart = false;
                    }
                }
                if (used > 0) cursor.bases(sequence, used);
            }
        }
        if (inHeader) cursor = open(header, spans, sink);
        if (cursor != null) cursor.finish(seen);
        if (seen.isEmpty()) throw new IOException("Empty FASTA " + path);
        for (String id : spans.keySet()) if (!seen.containsKey(id)) throw new IOException("Change file scaffold absent from " + path + ": " + id);
        return seen;
    }
}
