/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.*;
import java.util.Objects;

/** Complete CADD1.6 annotation/token joining, consequence hierarchy, PHRED and source output projection. */
public final class CaddPredictionPostprocessing {
    private CaddPredictionPostprocessing() { }
    public record Limits(long maximumSourceCharacters, long maximumOutputCharacters, long maximumRows,
                         CaddConsequenceHierarchy.Limits hierarchy) {
        public Limits {
            if (maximumSourceCharacters < 1 || maximumOutputCharacters < 1 || maximumRows < 1)
                throw new IllegalArgumentException("Positive complete-source/output/row capacities required");
            Objects.requireNonNull(hierarchy, "hierarchy");
        }
    }
    public record Statistics(long annotationRows, long sourceHeaderLines, long outputRows,
                             long collapsedAdjacentScoreRows, long sourceCharacters, long outputCharacters,
                             CaddConsequenceHierarchy.Statistics hierarchy) { }

    /**
     * Reconstructs the source novel-score TSV before the final join/sort/bgzip step. Each finite
     * original raw token must already have been bound to the complete original model evidence.
     * Source annotation rows contain no RawScore/PHRED targets. The caller binds their full
     * assembly-specific column count (114 for original GRCh37,132 for GRCh38), original order
     * and the complete conversion table. Input streams remain caller-owned. ISO-8859-1 stream
     * wrappers preserve original Python2 opaque-byte semantics, including UTF-8 bytes.
     *
     * includeAnnotations=false performs the original first-four/last-two projection and adjacent
     * uniq; all annotation rows still participate in the hierarchy. Any failure admits no complete
     * result, including any prefix written. An empty result supports no negative biological inference.
     */
    public static Statistics score(Reader annotations, Reader originalRawTokens, CaddCalibration calibration,
                                   Appendable output, long expectedRows, int annotationColumns,
                                   boolean includeAnnotations, Limits limits) throws IOException {
        Objects.requireNonNull(calibration, "calibration"); Objects.requireNonNull(output, "output");
        Objects.requireNonNull(limits, "limits");
        if (expectedRows < 0 || expectedRows > limits.maximumRows() || annotationColumns < 5)
            throw new IOException("Invalid complete CADD annotation/model row or column geometry");
        var prediction = new Prediction(annotations, originalRawTokens, expectedRows, annotationColumns, limits);
        var calibrated = new Calibrated(calibration, output, annotationColumns, includeAnnotations, limits);
        var hierarchy = CaddConsequenceHierarchy.transform(prediction, calibrated,
                new CaddConsequenceHierarchy.Options(true, false, false, limits.hierarchy()));
        calibrated.finish();
        if (prediction.rows != expectedRows || hierarchy.inputRows() != expectedRows || hierarchy.outputRows() != expectedRows
                || calibrated.rows + calibrated.collapsed != expectedRows
                || hierarchy.nonfiniteInputScores() != 0)
            throw new IOException("Original CADD complete annotation/score population differs; no complete result");
        return new Statistics(prediction.rows, prediction.headers, calibrated.rows, calibrated.collapsed,
                prediction.budget.characters, calibrated.characters, hierarchy);
    }

    private static final String WHITESPACE = " \t\r\n\u000b\f";
    private static String strip(String s) {
        int start = 0, end = s.length();
        while (start < end && WHITESPACE.indexOf(s.charAt(start)) >= 0) start++;
        while (end > start && WHITESPACE.indexOf(s.charAt(end - 1)) >= 0) end--;
        return s.substring(start, end);
    }
    private static boolean header(String s) { return s.startsWith("#") || s.startsWith("Chrom"); }
    private static final class Budget {
        final long maximum; long characters;
        Budget(long maximum) { this.maximum = maximum; }
        void add() throws IOException {
            if (characters >= maximum) throw new IOException("Complete CADD annotation/token source-character capacity exceeded; no subset");
            characters++;
        }
    }
    private static final class Lines {
        final Reader reader; final Budget budget; final int maximum;
        Lines(Reader reader, Budget budget, int maximum) { this.reader = Objects.requireNonNull(reader, "source reader"); this.budget = budget; this.maximum = maximum; }
        String next() throws IOException {
            var s = new StringBuilder(); int c;
            while ((c = reader.read()) != -1) {
                if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("Complete CADD postprocessing interrupted");
                budget.add();
                if (s.length() >= maximum) throw new IOException("Complete CADD annotation/token line capacity exceeded");
                if (c == '\n') break;
                s.append((char)c);
            }
            return c == -1 && s.isEmpty() ? null : s.toString();
        }
    }
    /** Source predictSKmodel append semantics, with explicit detection of inconsistent complete captures. */
    private static final class Prediction extends Reader {
        final Lines annotations, tokens; final Budget budget; final long expected; final int columns;
        long rows, headers; String pending = ""; int offset; boolean first = true, ended;
        Prediction(Reader annotations, Reader tokens, long expected, int columns, Limits limits) {
            budget = new Budget(limits.maximumSourceCharacters()); this.expected = expected; this.columns = columns;
            this.annotations = new Lines(annotations, budget, limits.hierarchy().maximumLineCharacters());
            this.tokens = new Lines(tokens, budget, limits.hierarchy().maximumLineCharacters());
        }
        String next() throws IOException {
            if (ended) return null;
            if (first) {
                String physical = annotations.next();
                if (physical == null) throw new IOException("Missing original CADD annotation header; no complete result");
                String line = strip(physical); String[] fields = line.split("\t", -1);
                if (!line.startsWith("#Chrom\tPos\tRef\tAlt\t") || fields.length != columns)
                    throw new IOException("Original complete CADD annotation header/column population differs");
                for (String field : fields) if (field.equals("RawScore") || field.contains("PHRED"))
                    throw new IOException("Scored targets cannot be supplied as original unscored CADD annotation inputs");
                headers++; first = false; return line + "\tRawScore\n";
            }
            String physical;
            while ((physical = annotations.next()) != null) {
                String line = strip(physical);
                if (header(line)) { headers++; continue; }
                if (rows >= expected) throw new IOException("Extra original CADD annotation rows beyond the complete model matrix");
                if (line.split("\t", -1).length != columns) throw new IOException("Original CADD annotation width differs at row " + (rows + 1));
                String token = tokens.next();
                if (token == null || token.indexOf('\t') >= 0) throw new IOException("Missing/malformed original CADD raw-score token at row " + (rows + 1));
                if (!Double.isFinite(CaddCalibration.parse(token))) throw new IOException("Nonfinite original CADD raw-score token is unassessable at row " + (rows + 1));
                rows++; return line + "\t" + token + "\n";
            }
            if (rows != expected || tokens.next() != null) throw new IOException("Complete CADD annotation/raw-token row populations differ");
            ended = true; return null;
        }
        @Override public int read(char[] buffer, int start, int length) throws IOException {
            Objects.checkFromIndexSize(start, length, buffer.length); if (length == 0) return 0;
            if (offset == pending.length()) { String value = next(); offset = 0; if (value == null) { pending = ""; return -1; } pending = value; }
            int count = Math.min(length, pending.length() - offset); pending.getChars(offset, offset + count, buffer, start); offset += count; return count;
        }
        @Override public void close() { /* Caller owns both source readers. */ }
    }
    private static final class Calibrated implements Appendable {
        final CaddCalibration calibration; final Appendable output; final int annotationColumns;
        final boolean include; final Limits limits; final StringBuilder line = new StringBuilder();
        String previous; long characters, rows, collapsed; boolean headerSeen;
        Calibrated(CaddCalibration calibration, Appendable output, int columns, boolean include, Limits limits) {
            this.calibration = calibration; this.output = output; this.annotationColumns = columns; this.include = include; this.limits = limits;
        }
        @Override public Appendable append(CharSequence s) throws IOException { return append(s, 0, s.length()); }
        @Override public Appendable append(CharSequence s, int start, int end) throws IOException {
            Objects.checkFromToIndex(start, end, s.length()); for (int i = start; i < end; i++) append(s.charAt(i)); return this;
        }
        @Override public Appendable append(char c) throws IOException {
            if (line.length() >= limits.hierarchy().maximumLineCharacters()) throw new IOException("Complete CADD calibrated line capacity exceeded");
            if (c == '\n') { emit(line.toString()); line.setLength(0); } else line.append(c); return this;
        }
        void emit(String text) throws IOException {
            String[] fields = text.split("\t", -1); boolean isHeader = text.startsWith("#");
            if (fields.length != annotationColumns + 1) throw new IOException("Complete CADD hierarchy output schema differs");
            String full;
            if (isHeader) {
                if (headerSeen || !fields[fields.length - 1].equals("RawScore")) throw new IOException("Invalid original CADD score header");
                headerSeen = true; full = text + "\tPHRED";
            } else {
                if (!headerSeen) throw new IOException("Original CADD score header missing");
                double raw = CaddCalibration.parse(fields[fields.length - 1]);
                if (!Double.isFinite(raw)) throw new IOException("Nonfinite original CADD selected score; no complete result");
                fields[fields.length - 1] = CaddCalibration.sourceRaw(raw);
                full = String.join("\t", fields) + "\t" + calibration.phred(raw);
            }
            String projected = full;
            if (!include) {
                String[] values = full.split("\t", -1);
                projected = String.join("\t", values[0], values[1], values[2], values[3], values[values.length - 2], values[values.length - 1]);
                if (projected.equals(previous)) { if (!isHeader) collapsed++; return; }
                previous = projected;
            }
            long length = projected.length() + 1L;
            if (length > limits.maximumOutputCharacters() - characters) throw new IOException("Complete CADD score-output character capacity exceeded; no subset");
            output.append(projected).append('\n'); characters += length; if (!isHeader) rows++;
        }
        void finish() throws IOException {
            if (!line.isEmpty() || !headerSeen) throw new IOException("Incomplete CADD calibrated output/header; no complete result");
        }
    }
}
