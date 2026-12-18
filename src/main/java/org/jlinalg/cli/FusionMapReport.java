/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** One sample from either the 21-column or 26-column human FusionMap report. */
record FusionMapReport(String header, String sample, boolean modern, List<Row> rows) {
    private static final String UNIQUE = ".UniqueCuttingPositionCount";
    private static final String COMMON = "Strand\tChromosome1\tPosition1\tChromosome2\tPosition2"
            + "\tKnownGene1\tKnownTranscript1\tKnownExonNumber1\tKnownTranscriptStrand1"
            + "\tKnownGene2\tKnownTranscript2\tKnownExonNumber2\tKnownTranscriptStrand2"
            + "\tFusionJunctionSequence\t";
    private static final String LEGACY = "SplicePattern\tFusionGene\tFrameShift";
    private static final String MODERN = "FusionGene\tSplicePattern\tSplicePatternClass\tFrameShift"
            + "\tFrameShiftClass\tDistance\tOnExonBoundary\tFilter";

    /** Data rows start at one. Keep annotations, lists and empty fields exactly as supplied. */
    record Row(int number, String[] fields) {
        Row {
            fields = fields.clone();
        }
        @Override public String[] fields() { return fields.clone(); }
        String id() { return fields[0]; }
        long unique() { return Long.parseLong(fields[1]); }
        long seeds() { return Long.parseLong(fields[2]); }
        long rescued() { return Long.parseLong(fields[3]); }
        String strand() { return fields[4]; }
        String chrA() { return fields[5]; }
        long posA() { return Long.parseLong(fields[6]); }
        String chrB() { return fields[7]; }
        long posB() { return Long.parseLong(fields[8]); }
        String pattern() { return fields[fields.length == 26 ? 19 : 18]; }
        String gene() { return fields[fields.length == 26 ? 18 : 19]; }
        long distance() { return chrA().equals(chrB()) ? Math.abs(posA() - posB()) : -1L; }
        String line() { return String.join("\t", fields); }
    }

    static FusionMapReport read(Path file) throws IOException {
        try (var reader = FollowupSupport.textReader(file)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Missing FusionMap header");
            checkText(header, 0);
            String[] names = header.split("\t", -1);
            if ((names.length != 21 && names.length != 26) || !names[1].endsWith(UNIQUE))
                throw new IOException("Supply a single-sample FusionMap report with 21 or 26 columns");
            boolean modern = names.length == 26;
            String sample = names[1].substring(0, names[1].length() - UNIQUE.length());
            String expected = "FusionID\t" + sample + UNIQUE + "\t" + sample + ".SeedCount\t"
                    + sample + ".RescuedCount\t" + COMMON + (modern ? MODERN : LEGACY);
            if (sample.isBlank() || !sample.equals(sample.strip()) || !expected.equals(header))
                throw new IOException("Check FusionMap column names, order and matching sample prefixes");

            var rows = new ArrayList<Row>();
            var ids = new HashSet<String>();
            String line;
            while ((line = reader.readLine()) != null) {
                int n = rows.size() + 1;
                checkText(line, n);
                String[] f = line.split("\t", -1);
                if (f.length != names.length) throw invalid(n, "expected " + names.length + " tab-separated fields");
                if (!identifier(f[0]) || !ids.add(f[0])) throw invalid(n, "invalid or repeated FusionID");
                if (!f[4].matches("[+-]{2}")) throw invalid(n, "expected two strand signs");
                if (!identifier(f[5]) || !identifier(f[7])) throw invalid(n, "check both chromosome names");
                long unique = integer(f[1], n, "UniqueCuttingPositionCount");
                long seeds = integer(f[2], n, "SeedCount");
                long rescued = integer(f[3], n, "RescuedCount");
                if (seeds > Long.MAX_VALUE - rescued) throw invalid(n, "combined support exceeds integer range");
                if (unique > seeds + rescued) throw invalid(n, "unique positions exceed seed plus rescued support");
                if (integer(f[6], n, "Position1") == 0 || integer(f[8], n, "Position2") == 0)
                    throw invalid(n, "expected positive one-based positions");
                Row row = new Row(n, f);
                if (modern) {
                    long supplied = f[23].equals("-1") ? -1L : integer(f[23], n, "Distance");
                    if (supplied != row.distance())
                        throw invalid(n, "Distance disagrees with chromosome names and positions");
                }
                rows.add(row);
            }
            return new FusionMapReport(header, sample, modern, List.copyOf(rows));
        }
    }

    private static void checkText(String text, int n) throws IOException {
        if (text.indexOf('\ufffd') >= 0 || text.chars().anyMatch(c -> c != '\t' && Character.isISOControl(c)))
            throw invalid(n, "check UTF-8 encoding and control characters");
    }

    private static boolean identifier(String text) {
        return !text.isEmpty() && !text.equals(".") && text.chars().noneMatch(Character::isWhitespace);
    }

    private static long integer(String text, int n, String field) throws IOException {
        if (!text.isEmpty() && text.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try {
                return Long.parseLong(text);
            } catch (NumberFormatException e) {
                throw invalid(n, field + " exceeds integer range");
            }
        }
        throw invalid(n, "expected a nonnegative integer in " + field);
    }

    private static IOException invalid(int n, String problem) {
        String where = n == 0 ? "header" : "data row " + n;
        return new IOException("FusionMap " + where + ". " + problem);
    }
}
