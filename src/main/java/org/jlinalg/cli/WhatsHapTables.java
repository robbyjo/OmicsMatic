/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.*;
import java.nio.file.*;
import java.util.*;

/** Original full phase-read/haplotag tables, without read-name deduplication. */
final class WhatsHapTables {
    private WhatsHapTables() { }
    private static final String PHASE = "#readname\tsource_id\tsample\tphaseset\thaplotype\tcovered_variants\tfirst_variant_pos\tlast_variant_pos";
    private static final String TAG = "#readname\thaplotype\tphaseset\tchromosome";
    private static final class Lines implements AutoCloseable {
        final Reader reader; final int maximum; final Runnable check;
        Lines(Path path, int maximum, Runnable check) throws IOException {
            this.maximum = maximum; this.check = check;
            reader = new BufferedReader(new InputStreamReader(Files.newInputStream(path), StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT)));
        }
        String next() throws IOException {
            var line = new StringBuilder();
            for (int c; (c = reader.read()) >= 0;) {
                check.run(); if (c == '\n') { if (!line.isEmpty() && line.charAt(line.length() - 1) == '\r') line.setLength(line.length() - 1); return line.toString(); }
                if (line.length() == maximum) throw new IOException("Original table record capacity exceeded"); line.append((char)c);
            }
            return line.isEmpty() ? null : line.toString();
        }
        @Override public void close() throws IOException { reader.close(); }
    }
    private static long integer(String value, long minimum, long maximum) throws IOException {
        if (!value.matches("-?(?:0|[1-9][0-9]*)")) throw new IOException("Malformed original WhatsHap table integer");
        try { long result = Long.parseLong(value); if (result < minimum || result > maximum) throw new IOException("Original table value outside declared population"); return result; }
        catch (NumberFormatException invalid) { throw new IOException("Original table numeric capacity exceeded", invalid); }
    }
    static long phase(Path table, List<String> samples, int sources, long maximumRows, int maximumLine, Runnable check) throws IOException {
        try (var input = new Lines(table, maximumLine, check)) {
            if (!PHASE.equals(input.next())) throw new IOException("Original complete phase-read table header differs"); long count = 0;
            for (String line; (line = input.next()) != null;) {
                if (count++ == maximumRows) throw new IOException("Whole phase-read report capacity exceeded"); String[] row = line.split("\t", -1);
                if (row.length != 8 || row[0].isEmpty() || !samples.contains(row[2])) throw new IOException("Original phase-read identity/sample population differs");
                integer(row[1], 0, sources - 1); integer(row[3], Integer.MIN_VALUE, Integer.MAX_VALUE); integer(row[4], 0, 1);
                integer(row[5], 1, Integer.MAX_VALUE); long first = integer(row[6], 1, Integer.MAX_VALUE); integer(row[7], first, Integer.MAX_VALUE);
            }
            return count;
        }
    }
    static long haplotag(Path table, Path originalOutputBam, long maximumRows, int maximumLine, Runnable check) throws IOException {
        try (var lines = new Lines(table, maximumLine, check);
                var bam = SamReaderFactory.makeDefault().samRecordFactory(WhatsHapAlignments.SOURCE_RECORDS).validationStringency(ValidationStringency.STRICT).setUseAsyncIo(false).open(originalOutputBam);
                var records = bam.iterator()) {
            if (!TAG.equals(lines.next())) throw new IOException("Original complete haplotag table header differs"); long count = 0;
            while (records.hasNext()) {
                check.run(); var record = records.next(); if (record.getReadUnmappedFlag() || record.isSecondaryOrSupplementary()) continue;
                if (count++ == maximumRows) throw new IOException("Whole haplotag table capacity exceeded"); String line = lines.next();
                if (line == null) throw new IOException("Original haplotag list omits a mapped primary record"); String[] row = line.split("\t", -1);
                Object hp = record.getAttribute("HP"), ps = record.getAttribute("PS"); String hap = hp == null ? "none" : "H" + hp;
                if (row.length != 4 || !row[0].equals(record.getReadName()) || !row[1].equals(hap)
                        || !row[2].equals(ps == null ? "none" : ps.toString()) || !row[3].equals(record.getReferenceName()))
                    throw new IOException("Original haplotag table differs from the complete ordered output BAM primary population");
            }
            if (lines.next() != null) throw new IOException("Original haplotag list adds rows beyond the complete primary population");
            return count;
        } catch (RuntimeException bad) { throw new IOException("Whole original haplotag table/BAM validation failed", bad); }
    }
}
