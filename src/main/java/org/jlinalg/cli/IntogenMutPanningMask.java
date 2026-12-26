/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.regex.Pattern;

/** MutPanningV2 b0bb243, Filter_Step2. Consume a completed BLAT DNA PSLX run. */
final class IntogenMutPanningMask {
    private IntogenMutPanningMask() {}

    private static final Pattern NAME = Pattern.compile(
            "([^\\s_:;]+)_(Uniform)?:([^\\s_:;]+)_(alt|ref)_([1-9][0-9]*);"
            + "(-?[0-9]+),([0-9]+);([1-9][0-9]*);([1-9]|1[0-9]|2[0-2]|X|Y),([1-9][0-9]*),([012])");
    private static final Pattern DNA = Pattern.compile("[ACGTN]+");

    private record Query(String sequence, int hotspot, String mask, boolean selected) {}

    static Map<String, Object> run(Path query, Path pslx, String cohort, boolean uniform,
                                   Path products, List<String> warnings) throws IOException {
        var queries = new LinkedHashMap<String, Query>();
        int duplicates = 0;
        try (var in = Files.newBufferedReader(query)) {
            String header;
            for (int line = 1; (header = in.readLine()) != null; line += 2) {
                String seq = in.readLine();
                String name = header.startsWith(">") ? header.substring(1) : "";
                var m = NAME.matcher(name);
                if (!m.matches() || seq == null || !DNA.matcher(seq).matches())
                    throw new IOException("Invalid MutPanning Query.fa at line " + line
                            + ". Supply the original two-line FASTA records from Filter_Step1.");
                try {
                    int first = Integer.parseInt(m.group(6)), last = Integer.parseInt(m.group(7));
                    Integer.parseInt(m.group(5));
                    Integer.parseInt(m.group(8));
                    Integer.parseInt(m.group(10));
                    if (first > 0 || first < -25 || last > 25 || seq.length() != last - first + 1)
                        throw new NumberFormatException();
                    boolean selected = cohort.equals(m.group(1)) && uniform == (m.group(2) != null)
                            && m.group(4).equals("alt");
                    String row = String.join("\t", m.group(3), m.group(9), m.group(10), m.group(11));
                    // The original name lookup returns the first matching FASTA index.
                    if (queries.putIfAbsent(name, new Query(seq, -first, row, selected)) != null) duplicates++;
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid MutPanning query coordinates or counts at line " + line
                            + ". Check the offsets and sequence length in Query.fa.", ex);
                }
            }
        }
        long selected = queries.values().stream().filter(Query::selected).count();
        if (selected == 0)
            throw new IOException("No alternate queries for this cohort and model. Check Query.fa and cohort selection.");
        var masked = new HashSet<String>();
        var observed = new HashSet<String>();
        long alignments = 0;
        try (var in = Files.newBufferedReader(pslx)) {
            String line;
            long number = 0;
            while ((line = in.readLine()) != null) {
                number++;
                if (line.strip().matches("-{8,}")) break;
                if (line.split("\t", -1).length == 23 && Character.isDigit(line.charAt(0)))
                    throw invalid(number, "alignment before header separator");
            }
            if (line == null) throw invalid(number, "missing header separator");
            while ((line = in.readLine()) != null) {
                number++;
                String[] f = line.split("\t", -1);
                if (f.length != 23) throw invalid(number, "expected 23 tab-separated fields");
                Query q = queries.get(f[9]);
                if (q == null) throw invalid(number, "query name absent from Query.fa");
                boolean hit;
                try {
                    hit = checkAlignment(f, q, number);
                } catch (NumberFormatException ex) {
                    throw invalid(number, "invalid numeric field");
                }
                if (!q.selected()) continue;
                alignments++;
                observed.add(f[9]);
                if (hit) masked.add(f[9]);
            }
        }
        if (observed.isEmpty())
            throw new IOException("No BLAT alignments for the selected alternate queries. "
                    + "Verify that BLAT finished and supplied DNA PSLX for this Query.fa.");
        if (duplicates > 0) warnings.add("Repeated FASTA identifiers (" + duplicates
                + "). Used the first query for each identifier, as in MutPanning.");
        if (observed.size() < selected) warnings.add((selected - observed.size())
                + " selected queries had no BLAT rows and remain unmasked. Verify the BLAT run completed.");
        try (var out = Files.newBufferedWriter(products.resolve("masked.tsv"), StandardOpenOption.CREATE_NEW)) {
            for (var entry : queries.entrySet()) {
                if (masked.contains(entry.getKey())) out.write(entry.getValue().mask() + "\n");
            }
        }
        return Map.of("queries", selected, "alignments", alignments, "masked", masked.size(),
                "cohort", cohort, "uniform", uniform);
    }

    private static IOException invalid(long line, String detail) {
        return new IOException("Invalid BLAT PSLX at line " + line + " (" + detail
                + "). Supply complete BLAT -out=pslx output with header for this Query.fa.");
    }

    private static int number(String value) {
        int n = Integer.parseInt(value);
        if (n < 0) throw new NumberFormatException();
        return n;
    }

    private static String[] blocks(String token, int expected, long line) throws IOException {
        if (token.endsWith(",")) token = token.substring(0, token.length() - 1);
        String[] items = token.split(",", -1);
        if (items.length != expected) throw invalid(line, "inconsistent block count");
        return items;
    }

    private static boolean checkAlignment(String[] f, Query q, long line) throws IOException {
        boolean reverse = f[8].equals("-");
        if (!reverse && !f[8].equals("+")) throw invalid(line, "expected a DNA strand");
        int size = number(f[10]), start = number(f[11]), end = number(f[12]);
        int targetSize = number(f[14]), targetStart = number(f[15]), targetEnd = number(f[16]);
        int count = number(f[17]);
        if (size != q.sequence().length() || end <= start || end > size || f[13].isBlank()
                || targetEnd <= targetStart || targetEnd > targetSize || count < 1 || count > size)
            throw invalid(line, "inconsistent query, target or block bounds");
        String[] lengths = blocks(f[18], count, line);
        String[] starts = blocks(f[19], count, line);
        String[] targets = blocks(f[20], count, line);
        String[] queryDna = blocks(f[21], count, line);
        String[] targetDna = blocks(f[22], count, line);
        int next = reverse ? size - end : start, nextTarget = targetStart;
        int bases = 0, qGaps = 0, tGaps = 0;
        for (int i = 0; i < count; i++) {
            int length = number(lengths[i]), a = number(starts[i]), b = number(targets[i]);
            if (length == 0 || a < next || b < nextTarget || length > size - a || length > targetEnd - b
                    || (i == 0 && (a != next || b != nextTarget)))
                throw invalid(line, "inconsistent block coordinates");
            if (a > next) qGaps++;
            if (b > nextTarget) tGaps++;
            next = a + length;
            nextTarget = b + length;
            bases += length;
            queryDna[i] = queryDna[i].toUpperCase(Locale.ROOT);
            targetDna[i] = targetDna[i].toUpperCase(Locale.ROOT);
            if (queryDna[i].length() != length || targetDna[i].length() != length
                    || !DNA.matcher(queryDna[i]).matches() || !DNA.matcher(targetDna[i]).matches())
                throw invalid(line, "invalid DNA block or length");
            // A name and length alone cannot distinguish stale alignments from this run.
            for (int j = 0; j < length; j++) {
                int offset = a + j;
                char base = q.sequence().charAt(reverse ? size - offset - 1 : offset);
                if (reverse) base = "TGCAN".charAt("ACGTN".indexOf(base));
                if (queryDna[i].charAt(j) != base)
                    throw invalid(line, "query DNA differs from Query.fa");
            }
        }
        if (next != (reverse ? size - start : end) || nextTarget != targetEnd
                || (long) number(f[0]) + number(f[1]) + number(f[2]) + number(f[3]) != bases
                || number(f[4]) != qGaps || number(f[5]) != end - start - bases
                || number(f[6]) != tGaps || number(f[7]) != targetEnd - targetStart - bases)
            throw invalid(line, "block totals do not match the alignment");
        if (count != 1) return false;

        // qStart is forward-oriented even on the minus strand. Require a single
        // continuous exact run spanning the hotspot across all three sequences.
        int runStart = start;
        for (int i = start; i < end; i++) {
            int j = reverse ? end - i - 1 : i - start;
            if (queryDna[0].charAt(j) != targetDna[0].charAt(j)) runStart = i + 1;
            if (runStart > q.hotspot()) return false;
            if (i >= q.hotspot() && i - runStart + 1 >= 25) return true;
        }
        return false;
    }
}
