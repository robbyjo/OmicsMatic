/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.regex.Pattern;

/** Reconcile HiFiAdapterFilt v3.0.0's plain FASTQ branch and its four result files (P068). */
final class LongReadQcHifi {
    private LongReadQcHifi() {}

    private record Hit(int end, boolean blocked) {}

    /** The input preflight has already verified unique FASTQ tokens. */
    static long audit(Path plain, Path dir, Path decisions) throws IOException {
        Path blast = result(dir, "reads.contaminant.blastout");
        Path blocklist = result(dir, "reads.blocklist");
        Path filtered = result(dir, "reads.filt.fastq.gz");
        Path stats = result(dir, "reads.stats");
        Map<String, Hit> hits = readHits(blast);
        checkBlocklist(blocklist, hits);

        // Upstream grep -F searches the entire flattened record for ID substrings.
        // Independently require exact token exclusions and intact retained records.
        Path pending = Files.createTempFile(decisions.toAbsolutePath().getParent(), ".hifi-", ".tsv");
        try {
            long total, retained;
            try (var input = LongReadQcFiles.reader(plain);
                 var output = LongReadQcFiles.reader(filtered);
                 var table = Files.newBufferedWriter(pending)) {
                table.write("input_row\tread_id\toriginal_length\tretained_length\toutput_records\tstatus\n");
                for (FastpFastq.Read r; (r = input.next()) != null;) {
                    String token = r.token();
                    Hit hit = hits.remove(token);
                    int length = r.sequence().length();
                    if (hit != null && hit.end > length)
                        throw new IOException("BLAST query coordinate exceeds input length at record " + r.ordinal());
                    boolean remove = hit != null && hit.blocked;
                    if (!remove) {
                        var kept = output.next();
                        if (kept == null || !kept.header().equals(r.header()) ||
                                !kept.sequence().equals(r.sequence()) || !kept.quality().equals(r.quality()) ||
                                !kept.originalPlus().equals(r.originalPlus()))
                            throw new IOException("HiFiAdapterFilt lost, changed or reordered input record "
                                    + r.ordinal() + ". Check for blocklist substring matches and header tabs");
                    }
                    table.write(r.ordinal() + "\t" + token + "\t" + length + "\t"
                            + (remove ? "0\t0\tremoved" : length + "\t1\tretained") + "\n");
                }
                require(hits.isEmpty(), "BLAST table contains an unknown input token");
                require(output.next() == null, "Extra record in filtered FASTQ");
                var before = input.completeStats();
                var after = output.completeStats();
                require(!before.gzip() && after.gzip(), "Expected plain input and gzip-compressed filtered FASTQ");
                require(!before.unterminatedFinalLine() && !after.unterminatedFinalLine(),
                        "Incomplete terminal FASTQ line");
                total = before.reads();
                retained = after.reads();
            }
            require(total > 0, "Cannot audit a HiFiAdapterFilt run without input records");
            checkStats(stats, total, retained);
            Files.move(pending, decisions);
            return retained;
        } finally {
            Files.deleteIfExists(pending);
        }
    }

    private static Path result(Path dir, String name) throws IOException {
        Path p = dir.resolve(name);
        require(Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS), "Missing or invalid HiFiAdapterFilt result " + name);
        return p;
    }

    private static Map<String, Hit> readHits(Path path) throws IOException {
        Map<String, Hit> hits = new HashMap<>();
        try (var reader = Files.newBufferedReader(path)) {
            long row = 0;
            for (String line; (line = reader.readLine()) != null;) {
                row++;
                String[] f = line.split("\t", -1);
                try {
                    require(f.length == 12 && token(f[0]), "Expected 12 BLAST fields and a query token");
                    boolean first = f[1].contains("NGB00972");
                    boolean second = f[1].contains("NGB00973");
                    require(first != second && token(f[1]), "Unexpected adapter database record");
                    double identity = number(f[2]);
                    int length = integer(f[3]);
                    int q1 = integer(f[6]), q2 = integer(f[7]);
                    int s1 = integer(f[8]), s2 = integer(f[9]);
                    require(identity <= 100 && length > 0 && integer(f[4]) <= length && integer(f[5]) <= length
                            && Math.min(q1, q2) > 0 && Math.min(s1, s2) > 0
                            && Math.abs(q2 - q1) < length && Math.abs(s2 - s1) < length,
                            "Invalid identity, counts or coordinates");
                    number(f[10]);
                    number(f[11]);
                    // hifiadapterfilt.sh line 236 uses two length cutoffs even at defaults.
                    var hit = new Hit(Math.max(q1, q2), identity >= 97 && length >= (first ? 44 : 34));
                    hits.merge(f[0], hit, (a, b) -> new Hit(Math.max(a.end, b.end), a.blocked || b.blocked));
                } catch (IllegalArgumentException | IOException e) {
                    throw new IOException("Check reads.contaminant.blastout row " + row + ". " + e.getMessage(), e);
                }
            }
        }
        return hits;
    }

    private static boolean token(String s) {
        return !s.isEmpty() && s.chars().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c));
    }

    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern NUMBER = Pattern.compile("[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?");

    private static int integer(String text) {
        if (!INTEGER.matcher(text).matches()) throw new IllegalArgumentException("Expected a nonnegative integer");
        return Integer.parseInt(text);
    }

    private static double number(String text) throws IOException {
        require(NUMBER.matcher(text).matches(), "Expected a nonnegative number");
        double value = Double.parseDouble(text);
        require(Double.isFinite(value), "Expected a finite number");
        return value;
    }

    private static void checkBlocklist(Path path, Map<String, Hit> hits) throws IOException {
        var listed = new HashSet<String>();
        try (var reader = Files.newBufferedReader(path)) {
            for (String id; (id = reader.readLine()) != null;) {
                Hit hit = hits.get(id);
                require(hit != null && hit.blocked && listed.add(id),
                        "Unexpected or duplicate entry in reads.blocklist");
            }
        }
        long expected = hits.values().stream().filter(Hit::blocked).count();
        require(listed.size() == expected, "reads.blocklist is missing qualifying BLAST queries");
    }

    private static final Pattern PERCENT = Pattern.compile("([0-9]+) \\(([^ ]+)% of total\\)");

    private static void checkStats(Path file, long total, long retained) throws IOException {
        var lines = Files.readAllLines(file).stream().filter(s -> !s.isBlank()).toList();
        require(lines.size() == 7 && lines.get(0).startsWith("Started on ") &&
                lines.get(1).equals("For the reads dataset:") &&
                lines.get(2).equals("Removing reads containing adapters a minimum of 44 bp in length and 97% match.") &&
                lines.get(3).equals("Number of ccs reads: " + total) && lines.get(6).startsWith("Finished on "),
                "Check reads.stats for the expected headers, default settings and input count");
        long removed = total - retained;
        double pct = checkMetric(lines.get(4), "Number of adapter contaminated ccs reads: ", removed,
                (double) removed / total * 100);
        // Upstream subtracts the already rounded printed percentage from 100 (lines 250–252).
        checkMetric(lines.get(5), "Number of ccs reads retained: ", retained, 100 - pct);
    }

    private static double checkMetric(String line, String prefix, long count, double expected) throws IOException {
        require(line.startsWith(prefix), "Missing count in reads.stats");
        var m = PERCENT.matcher(line.substring(prefix.length()));
        require(m.matches() && m.group(1).equals(Long.toString(count)), "Count disagrees with FASTQ in reads.stats");
        double pct = number(m.group(2));
        // awk's default numeric output uses six significant digits.
        double unit = expected == 0 ? 0 : Math.pow(10, Math.floor(Math.log10(expected)) - 5);
        require(pct <= 100 && Math.abs(pct - expected) <= 0.500001 * unit,
                "Percentage disagrees with counts in reads.stats");
        return pct;
    }

    private static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }
}
