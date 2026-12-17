/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.Set;
import java.util.regex.Pattern;

/** Streaming normalization of stranded, single-mark P110 bedMethyl tables. */
final class ModcallTable {
    private ModcallTable() {}

    /** Covered counts rows with a positive denominator. Valid includes other modifications. */
    record Summary(long rows, long covered, long valid, long modified, long canonical, long other, long filtered) {}

    private static final String HEADER =
            "chrom\tstart\tend\tmark\tstrand\tvalid\tmodified\tcanonical\tother\tfiltered\tfraction\n";
    private static final Pattern PERCENT = Pattern.compile("[0-9]{1,3}(?:\\.[0-9]{1,2})?");

    static Summary read(Path bed, String tool, String mark, Path sites) throws IOException {
        boolean kit = "modkit".equals(tool);
        if ((!kit && !"modbam2bed".equals(tool)) || !("6mA".equals(mark) || (!kit && "5mC".equals(mark))))
            throw new IOException("Choose modkit with 6mA, or modbam2bed with 6mA or 5mC");

        try (var reader = Files.newBufferedReader(bed)) {
            BufferedWriter writer = Files.newBufferedWriter(sites, StandardOpenOption.CREATE_NEW);
            try (writer) {
                return parse(reader, writer, kit, mark);
            } catch (IOException | RuntimeException ex) {
                // Only remove an incomplete output opened by this invocation.
                try { Files.deleteIfExists(sites); }
                catch (IOException cleanup) { ex.addSuppressed(cleanup); }
                throw ex;
            }
        }
    }

    private static Summary parse(BufferedReader in, BufferedWriter out, boolean kit, String mark) throws IOException {
        out.write(HEADER);
        long rows = 0, covered = 0, valid = 0, modified = 0, canonical = 0, other = 0, filtered = 0;
        Set<String> chromosomes = new HashSet<>();
        String chrom = null;
        long previous = -1;
        int strands = 0;
        for (String line; (line = in.readLine()) != null; ) {
            try {
                rows = Math.incrementExact(rows);
                String[] f = line.split("\t", -1);
                if (f.length != (kit ? 18 : 16))
                    throw new IllegalArgumentException("Expected " + (kit ? 18 : 16) + " tab-separated columns");
                if (!f[0].equals(chrom)) {
                    if (f[0].isEmpty() || f[0].chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                        throw new IllegalArgumentException("Invalid chromosome name");
                    if (!chromosomes.add(f[0])) throw new IllegalArgumentException("Chromosome reappears out of order");
                    chrom = f[0];
                    previous = -1;
                }
                long start = count(f, 1), end = count(f, 2);
                if (end != Math.incrementExact(start) || start != count(f, 6) || end != count(f, 7))
                    throw new IllegalArgumentException("Expected matching one-base BED intervals");
                if (!f[3].equals(kit ? "a" : mark)) throw new IllegalArgumentException("Wrong modification label");
                if (!f[8].equals(kit ? "255,0,0" : "0,0,0"))
                    throw new IllegalArgumentException("Unexpected bedMethyl color");
                int strand = switch (f[5]) {
                    case "+" -> 1;
                    case "-" -> 2;
                    default -> throw new IllegalArgumentException("Expected + or - strand");
                };
                if (start < previous) throw new IllegalArgumentException("Positions out of order");
                if (start != previous) strands = 0;
                if ((strands & strand) != 0) throw new IllegalArgumentException("Duplicate stranded site");
                previous = start;
                strands |= strand;

                long score = count(f, 4), depth = count(f, 9);
                long m = count(f, kit ? 11 : 12), c = count(f, kit ? 12 : 11);
                long alt = count(f, kit ? 13 : 15), fail = count(f, kit ? 15 : 13);
                long n = Math.addExact(Math.addExact(m, c), alt);
                long accounted = Math.addExact(Math.addExact(n, fail), count(f, kit ? 17 : 14));
                if (kit) {
                    // Modkit v0.4.2. Deletions, failures, mismatches and no-calls are excluded.
                    Math.addExact(accounted, Math.addExact(count(f, 14), count(f, 16)));
                    if (depth != n || score != n)
                        throw new IllegalArgumentException("Valid coverage and score must match the three call counts");
                } else {
                    // modbam2bed v0.9.1 counts.c print_record includes alternate calls in
                    // both the valid denominator and score. Depth also includes substitutions/deletions.
                    if (accounted > depth || score != bedScore(n, depth))
                        throw new IllegalArgumentException("Inconsistent strand depth or score");
                }
                checkPercent(f[10], m, n, kit);
                if (n > 0) covered = Math.incrementExact(covered);
                valid = Math.addExact(valid, n);
                modified = Math.addExact(modified, m);
                canonical = Math.addExact(canonical, c);
                other = Math.addExact(other, alt);
                filtered = Math.addExact(filtered, fail);
                String fraction = n == 0 ? "NA" : Double.toString((double) m / n);
                out.write(chrom + "\t" + start + "\t" + end + "\t" + mark + "\t" + f[5] + "\t" + n
                        + "\t" + m + "\t" + c + "\t" + alt + "\t" + fail + "\t" + fraction + "\n");
            } catch (IllegalArgumentException | ArithmeticException ex) {
                throw new IOException("Invalid bedMethyl row " + rows + ". " + ex.getMessage(), ex);
            }
        }
        return new Summary(rows, covered, valid, modified, canonical, other, filtered);
    }

    private static long count(String[] fields, int index) {
        String value = fields[index];
        for (int i = 0; i < value.length(); i++) {
            if (value.charAt(i) < '0' || value.charAt(i) > '9')
                throw new IllegalArgumentException("Expected unsigned integer at column " + (index + 1));
        }
        return Long.parseLong(value);
    }

    private static long bedScore(long n, long depth) {
        if (depth == 0) return 0;
        if (n <= Long.MAX_VALUE / 1000) return 1000 * n / depth;
        return BigInteger.valueOf(n).multiply(BigInteger.valueOf(1000)).divide(BigInteger.valueOf(depth)).longValueExact();
    }

    private static void checkPercent(String raw, long m, long n, boolean kit) {
        if (n == 0 && ("nan".equalsIgnoreCase(raw) || "-nan".equalsIgnoreCase(raw))) return;
        if (!PERCENT.matcher(raw).matches()) throw new IllegalArgumentException("Expected a finite percentage");
        double shown = Double.parseDouble(raw);
        if (n == 0) {
            if (kit && shown == 0) return;
            throw new IllegalArgumentException("Reported percentage without valid calls");
        }
        // Two decimals in percent units. Include the upstream single-precision calculation near ties.
        double sourceFloat = kit ? ((float) m / n) * 100f : (100f * m) / n;
        double error = Math.min(Math.abs(shown - sourceFloat), Math.abs(shown - 100.0 * m / n));
        if (shown > 100 || error > 0.00500000001)
            throw new IllegalArgumentException("Percentage disagrees with the modification counts");
    }
}
