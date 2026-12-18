/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import java.util.regex.Pattern;

/**
 * P164 assembly curation. Rank chromosome scaffolds separately for each TLC contig.
 * The authors describe cumulative lengths without specifying the exact field. Use
 * the reported block (column 11) and expose four coordinate-based sensitivity
 * rankings. These scores alone do not establish Hi-C support or final placement.
 */
final class MashMapSummary {
    private MashMapSummary() {}

    private static final String SCORES = "query\ttarget\trecords\tduplicate_records\tblock_bp"
            + "\tquery_span_bp\ttarget_span_bp\tquery_union_bp\ttarget_union_bp\tblock_span_mismatches"
            + "\ttop_block\ttop_query_span\ttop_target_span\ttop_query_union\ttop_target_union\n";
    private static final String QUERIES = "query\tquery_length\trecords\tduplicate_records"
            + "\tmapped_targets\tbest_block_bp\ttop_count\tstatus\n";
    private static final Pattern DECIMAL = Pattern.compile("[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?");

    static long summarize(Path paf, Path queries, Path targets, Path output) throws IOException {
        return summarize(paf, fastaLengths(queries), fastaLengths(targets), output);
    }

    /** Dictionaries allow a caller that already staged FASTA to avoid a second pass. */
    static long summarize(Path paf, Map<String,Long> queries, Map<String,Long> targets, Path output)
            throws IOException {
        checkDictionary(queries);
        checkDictionary(targets);
        var order = new HashMap<String,Integer>();
        for (String target : targets.keySet()) order.put(target, order.size());
        var groups = new HashMap<String,Map<String,Score>>();
        var seen = new HashSet<String>();
        try (var reader = Files.newBufferedReader(paf)) {
            String line;
            long n = 0;
            while ((line = reader.readLine()) != null) {
                n++;
                try {
                    var f = line.split("\t", -1);
                    if (f.length != 14 && f.length != 15)
                        throw new IOException("Expected MashMap 3.1.1 PAF with id:f and kc:f tags");
                    long queryLength = number(f[1]), targetLength = number(f[6]);
                    if (!Objects.equals(queries.get(f[0]), queryLength)
                            || !Objects.equals(targets.get(f[5]), targetLength))
                        throw new IOException("Query or target name or length differs from FASTA");
                    if (!f[4].equals("+") && !f[4].equals("-")) throw new IOException("Invalid strand");
                    long qs = number(f[2]), qe = number(f[3]), ts = number(f[7]), te = number(f[8]);
                    // v3.1.1 computeMap.hpp, mappingBoundarySanityCheck: the target end
                    // can be clipped to length - 1 after blockLength was computed.
                    long block = number(f[10]);
                    if (qs >= qe || qe > queryLength || ts > te || te > targetLength
                            || (ts == te && te != targetLength - 1) || block < Math.max(qe - qs, te - ts))
                        throw new IOException("Invalid half-open coordinates or alignment block length");
                    number(f[9]); // Conserved sketches, not matching bases.
                    if (number(f[11]) > 255) throw new IOException("Invalid mapping quality");
                    // Default keep_low_pct_id admits estimates below --pi. No second cutoff.
                    tag(f[12], "id:f:", true);
                    tag(f[13], "kc:f:", false);
                    if (f.length == 15) tag(f[14], "jc:f:", true);
                    var pairs = groups.computeIfAbsent(f[0], k -> new TreeMap<>(Comparator.comparingInt(order::get)));
                    var score = pairs.computeIfAbsent(f[5], k -> new Score());
                    score.add(qs, qe, ts, te, block, !seen.add(line));
                } catch (IOException | ArithmeticException | NumberFormatException e) {
                    throw new IOException("MashMap PAF row " + n + ". " + e.getMessage(), e);
                }
            }
        }

        var created = new ArrayList<Path>();
        try (var byPair = create(output.resolve("scores.tsv"), created);
             var byQuery = create(output.resolve("queries.tsv"), created)) {
            byPair.write(SCORES);
            byQuery.write(QUERIES);
            long mapped = 0;
            for (var entry : queries.entrySet()) {
                String name = entry.getKey();
                var pairs = groups.getOrDefault(name, Map.of());
                long records = 0, duplicates = 0;
                long[] best = new long[5];
                for (var score : pairs.values()) {
                    records += score.records;
                    duplicates += score.duplicates;
                    score.measure();
                    for (int i = 0; i < best.length; i++) best[i] = Math.max(best[i], score.bp[i]);
                }
                int topCount = 0;
                for (var pair : pairs.entrySet()) {
                    var score = pair.getValue();
                    if (score.bp[0] == best[0]) topCount++;
                    byPair.write(name + "\t" + pair.getKey() + "\t" + score.records + "\t" + score.duplicates);
                    for (long value : score.bp) byPair.write("\t" + value);
                    byPair.write("\t" + score.mismatches);
                    for (int i = 0; i < best.length; i++) byPair.write(score.bp[i] == best[i] ? "\t1" : "\t0");
                    byPair.write('\n');
                }
                if (topCount > 0) mapped++;
                String status = topCount == 0 ? "UNMAPPED" : topCount == 1 ? "UNIQUE" : "TIED";
                byQuery.write(name + "\t" + entry.getValue() + "\t" + records + "\t" + duplicates + "\t"
                        + pairs.size() + "\t" + best[0] + "\t" + topCount + "\t" + status + "\n");
            }
            return mapped;
        } catch (IOException | RuntimeException failure) {
            for (Path p : created) {
                try { Files.deleteIfExists(p); }
                catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            }
            throw failure;
        }
    }

    private static BufferedWriter create(Path path, List<Path> created) throws IOException {
        var writer = Files.newBufferedWriter(path, StandardOpenOption.CREATE_NEW);
        created.add(path);
        return writer;
    }

    private static long number(String text) throws IOException {
        if (text.isEmpty() || text.charAt(0) < '0' || text.charAt(0) > '9')
            throw new IOException("Expected a nonnegative integer");
        return Long.parseLong(text);
    }

    private static void tag(String text, String prefix, boolean fraction) throws IOException {
        if (!text.startsWith(prefix) || !DECIMAL.matcher(text.substring(prefix.length())).matches())
            throw new IOException("Expected numeric " + prefix + " tag");
        double value = Double.parseDouble(text.substring(prefix.length()));
        if (!Double.isFinite(value) || (fraction && value > 1))
            throw new IOException("Out-of-range " + prefix + " tag. Supply default fraction units");
    }

    private record Span(long start, long end) {}

    private static final class Score {
        long records, duplicates, mismatches;
        final long[] bp = new long[5]; // block, query sum, target sum, query union, target union
        final List<Span> query = new ArrayList<>(), target = new ArrayList<>();

        void add(long qs, long qe, long ts, long te, long block, boolean repeated) {
            records++;
            if (repeated) duplicates++;
            bp[0] = Math.addExact(bp[0], block);
            bp[1] = Math.addExact(bp[1], qe - qs);
            bp[2] = Math.addExact(bp[2], te - ts);
            if (block != Math.max(qe - qs, te - ts)) mismatches++;
            query.add(new Span(qs, qe));
            target.add(new Span(ts, te));
        }

        void measure() {
            bp[3] = union(query);
            bp[4] = union(target);
        }

        private static long union(List<Span> spans) {
            spans.sort(Comparator.comparingLong(Span::start));
            long total = 0, end = 0;
            for (Span s : spans) {
                if (s.end > end) {
                    total += s.end - Math.max(end, s.start);
                    end = s.end;
                }
            }
            return total;
        }
    }

    private static void checkDictionary(Map<String,Long> records) throws IOException {
        if (records.isEmpty()) throw new IOException("Empty FASTA dictionary");
        for (var row : records.entrySet()) {
            if (row.getKey() == null || !row.getKey().matches("[!-~]+")
                    || row.getValue() == null || row.getValue() <= 0)
                throw new IOException("Invalid FASTA name or length");
        }
    }

    /** Read only first-token names and lengths, including Ns. Never buffer an entire chromosome. */
    static Map<String,Long> fastaLengths(Path source) throws IOException {
        var lengths = new LinkedHashMap<String,Long>();
        var id = new StringBuilder();
        boolean header = false, description = false, start = true;
        String name = null;
        long length = 0;
        boolean[] dna = new boolean[128];
        for (char c : "ACGTRYSWKMBDHVNacgtryswkmbdhvn".toCharArray()) dna[c] = true;
        try (var reader = Files.newBufferedReader(source)) {
            char[] buf = new char[65536];
            for (int n; (n = reader.read(buf)) >= 0; ) {
                for (int i = 0; i < n; i++) {
                    char c = buf[i];
                    if (c == '\n' || c == '\r') {
                        if (header) {
                            if (id.isEmpty()) throw new IOException("Missing FASTA identifier");
                            name = id.toString();
                            id.setLength(0);
                            header = false;
                        }
                        start = true;
                        continue;
                    }
                    if (start && c == '>') {
                        if (name != null) put(lengths, name, length);
                        length = 0;
                        header = true;
                        description = false;
                    } else if (header) {
                        if (c == ' ' || c == '\t') description = true;
                        if (!description) {
                            if (id.length() >= 1_048_576) throw new IOException("FASTA identifier too long");
                            id.append(c);
                        }
                    } else {
                        if (name == null || c >= dna.length || !dna[c])
                            throw new IOException("Expected uncompressed FASTA with ungapped IUPAC DNA");
                        length++;
                    }
                    start = false;
                }
            }
        }
        if (header || name == null) throw new IOException("Missing FASTA sequence");
        put(lengths, name, length);
        return lengths;
    }

    private static void put(Map<String,Long> lengths, String id, long n) throws IOException {
        if (n == 0 || !id.matches("[!-~]+") || lengths.putIfAbsent(id, n) != null)
            throw new IOException("Empty sequence or invalid or repeated FASTA identifier " + id);
    }
}
