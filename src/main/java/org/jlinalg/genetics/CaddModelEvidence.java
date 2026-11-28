/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.*;
import java.util.Objects;

/**
 * Complete streaming audit of original CADD model input, transformed FP32 cells and FP64 decisions.
 * The caller binds the complete model, original parser/export process, source file hashes,
 * assembly and row order. This does not annotate variants or authenticate captured evidence.
 */
public final class CaddModelEvidence {
    private CaddModelEvidence() { }

    public record Limits(long maximumRows, long maximumFeatureValues, int maximumFeatures) {
        public Limits {
            if (maximumRows < 1 || maximumFeatureValues < 1 || maximumFeatures < 1)
                throw new IllegalArgumentException("Positive whole-matrix capacities are required");
        }
    }
    public record Statistics(long rows, long featureValues, long exactRawBitRows,
                             long boundedDifferentRawBitRows, double maximumAbsoluteRawDifference,
                             double maximumRelativeRawDifference, double maximumNumericalEnvelope) { }
    @FunctionalInterface public interface RowCheck {
        /** One-based source row; additional complete annotation/token checks belong to the caller. */
        void accept(long row, double sourceRaw, CaddLinearScoring.Prediction nativePrediction) throws IOException;
    }

    /**
     * All streams use explicit little-endian IEEE754 binary values in original row/feature order.
     * Requires EOF immediately after the complete declared matrices; no tail, feature or row is ignored.
     * Streams remain caller-owned. A failure, including a callback failure, returns no complete audit;
     * callers must retain diagnostics, label any partial ledger FAIL2 and admit no complete result.
     * Zero source rows are explicit empty evidence and support no negative biological inference.
     */
    public static Statistics audit(CaddLinearScoring model, InputStream originalFloat32,
                                   InputStream sourceScaledFloat32, InputStream sourceRawFloat64,
                                   long expectedRows, Limits limits, RowCheck rowCheck) throws IOException {
        Objects.requireNonNull(model, "model"); Objects.requireNonNull(limits, "limits");
        Objects.requireNonNull(rowCheck, "rowCheck");
        int features = model.features(); long values;
        try { values = Math.multiplyExact(expectedRows, features); }
        catch (ArithmeticException failure) { throw new IOException("Complete CADD matrix geometry overflows; no subset", failure); }
        if (expectedRows < 0 || expectedRows > limits.maximumRows() || features > limits.maximumFeatures()
                || values > limits.maximumFeatureValues()) throw new IOException("Complete CADD model/matrix capacity exceeded; no row or feature subset");
        var input = data(originalFloat32); var scaled = data(sourceScaledFloat32); var raw = data(sourceRawFloat64);
        float[] row = new float[features], transformed = new float[features];
        long exact = 0, different = 0; double maximumAbsolute = 0, maximumRelative = 0, maximumEnvelope = 0;
        for (long index = 0; index < expectedRows; index++) {
            long ordinal = index + 1;
            if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("Complete CADD model audit interrupted; no complete result");
            try {
                for (int column = 0; column < features; column++) row[column] = Float.intBitsToFloat(Integer.reverseBytes(input.readInt()));
                model.transform(row, transformed);
                for (int column = 0; column < features; column++) {
                    int observed = Integer.reverseBytes(scaled.readInt()), expected = Float.floatToRawIntBits(transformed[column]);
                    if (observed != expected) throw new IOException("Original CADD FP32 scaling differs at row " + ordinal + ", feature " + (column + 1)
                            + ": source bits=" + Integer.toUnsignedString(observed, 16) + ", native bits=" + Integer.toUnsignedString(expected, 16));
                }
                double source = Double.longBitsToDouble(Long.reverseBytes(raw.readLong()));
                var prediction = model.predict(row);
                if (!Double.isFinite(source) || source < prediction.lower() || source > prediction.upper())
                    throw new IOException("Original CADD raw decision is nonfinite or outside the native numerical envelope at row " + ordinal
                            + ": source=" + Double.toHexString(source) + ", native=" + Double.toHexString(prediction.rawScore())
                            + ", envelope=" + Double.toHexString(prediction.floatingPointEnvelope()));
                double difference = Math.abs(source - prediction.rawScore());
                double denominator = Math.max(Math.abs(source), Math.abs(prediction.rawScore()));
                double relative = denominator == 0 ? 0 : difference / denominator;
                if (!Double.isFinite(difference) || !Double.isFinite(relative))
                    throw new IOException("Unbounded CADD comparison diagnostic at row " + ordinal + "; no complete result");
                if (Double.doubleToRawLongBits(source) == Double.doubleToRawLongBits(prediction.rawScore())) exact++;
                else different++;
                maximumAbsolute = Math.max(maximumAbsolute, difference);
                maximumRelative = Math.max(maximumRelative, relative);
                maximumEnvelope = Math.max(maximumEnvelope, prediction.floatingPointEnvelope());
                rowCheck.accept(ordinal, source, prediction);
            } catch (EOFException failure) {
                throw new IOException("Incomplete original CADD input/scaled/raw matrix at row " + ordinal + "; no complete result", failure);
            } catch (IllegalArgumentException | ArithmeticException failure) {
                throw new IOException("Original CADD model/matrix numerical operation failed at row " + ordinal + "; no complete result", failure);
            }
        }
        if (input.read() != -1 || scaled.read() != -1 || raw.read() != -1)
            throw new IOException("Extra original CADD input/scaled/raw bytes beyond the complete declared row population; no truncated audit");
        return new Statistics(expectedRows, values, exact, different, maximumAbsolute, maximumRelative, maximumEnvelope);
    }
    private static DataInputStream data(InputStream stream) {
        return new DataInputStream(new BufferedInputStream(Objects.requireNonNull(stream, "matrix stream"), 65536));
    }
}
