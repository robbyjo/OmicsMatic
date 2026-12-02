/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.gwas;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

/**
 * Reads the original GCTB 2.05beta streaming sparse MCMC format and reproduces
 * its float posterior accumulators. This does not fit a Bayesian model or prove
 * that an original chain completed. Complete parameter traces and input/output
 * populations must be checked separately by the calling workflow.
 */
public final class GctbPosteriorSamples {
    private GctbPosteriorSamples() { }

    /** Complete-population capacities; exceeding one refuses the whole read. */
    public record Limits(long maximumBytes, long maximumCells, long maximumRecords, int maximumColumns) {
        public Limits {
            if (maximumBytes < 12 || maximumCells < 1 || maximumRecords < 0 || maximumColumns < 1)
                throw new IllegalArgumentException("Positive complete MCMC capacities required");
        }
    }

    /**
     * Original unscaled, unflipped moments; nonfinite source arithmetic is retained.
     * Sparse omission loses the sign of dense zero values: lastSample contains
     * positive zero for omitted entries and cannot establish their original
     * dense signed-zero bits. No such information is invented from the stream.
     */
    public record Result(int sampledRows, int columns, int posteriorArrayRows,
                         int actualPosteriorSamples, long storedRecords,
                         float[] mean, float[] squaredMean, float[] nonzeroProbability,
                         float[] lastSample) {
        /** Original sqrt(E[x*x]-E[x]^2), without replacing negative variance or NaN. */
        public float[] standardDeviations() {
            float[] values = new float[columns];
            for (int i = 0; i < columns; i++)
                values[i] = (float) Math.sqrt(squaredMean[i] - mean[i] * mean[i]);
            return values;
        }
    }

    /**
     * Read every original little-endian (row, column, float) record, filling
     * implicit zeros. Rows are iterations 0, thin, 2*thin, ... . The upstream
     * header's third integer is an unused zero, not the record count. An
     * unaligned burn-in retains the upstream zero slot and denominator rule.
     * The source constructor cannot safely represent a nondivisible chain
     * length, so that inconsistent shape is refused, never rounded or repaired.
     */
    public static Result read(Path file, int chainLength, int burnin, int thin, Limits limits)
            throws IOException {
        if (thin < 1 || chainLength < 1 || burnin < 0 || burnin >= chainLength
                || chainLength % thin != 0)
            throw new IllegalArgumentException("Original stream needs chainLength>burnin>=0, thin>0 and chainLength divisible by thin; no rounding");
        long bytes = Files.size(file);
        if (bytes < 12 || bytes > limits.maximumBytes() || (bytes - 12) % 12 != 0)
            throw new IOException("Incomplete original MCMC header/record or whole-file byte capacity exceeded");
        long records = (bytes - 12) / 12;
        if (records > limits.maximumRecords()) throw new IOException("Whole MCMC record capacity exceeded");
        int rows = chainLength / thin;
        try (DataInputStream input = new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
            long declaredRows = unsigned(input), declaredColumns = unsigned(input), unused = unsigned(input);
            if (declaredRows != rows || declaredColumns < 1 || declaredColumns > limits.maximumColumns()
                    || unused != 0 || declaredRows * declaredColumns > limits.maximumCells())
                throw new IOException("Original stream shape, unused-zero header or whole-population capacity differs");
            int columns = (int) declaredColumns;
            float[] mean = new float[columns], squared = new float[columns], probability = new float[columns];
            float[] sample = new float[columns];
            Cursor cursor = new Cursor(input, records, rows, columns);
            cursor.next();
            int posteriorSamples = 0;
            for (int row = 0; row < rows; row++) {
                if (Thread.currentThread().isInterrupted()) throw new IOException("Complete MCMC read interrupted");
                Arrays.fill(sample, 0);
                while (cursor.present && cursor.row == row) {
                    sample[cursor.column] = cursor.value;
                    cursor.next();
                }
                if ((long) row * thin < burnin) continue;
                posteriorSamples++;
                float denominator = row - burnin / thin + 1;
                for (int column = 0; column < columns; column++) {
                    float value = sample[column];
                    mean[column] += (value - mean[column]) / denominator;
                    squared[column] += (value * value - squared[column]) / denominator;
                    float nonzero = value == 0 ? 0 : 1;
                    probability[column] += (nonzero - probability[column]) / denominator;
                }
            }
            if (cursor.present || input.read() != -1 || Files.size(file) != bytes)
                throw new IOException("Original MCMC population changed or has excess records");
            return new Result(rows, columns, rows - burnin / thin, posteriorSamples, records,
                    mean, squared, probability, sample);
        } catch (EOFException failure) {
            throw new IOException("Truncated original MCMC record; no prefix admitted", failure);
        }
    }

    private static long unsigned(DataInputStream input) throws IOException {
        return Integer.toUnsignedLong(Integer.reverseBytes(input.readInt()));
    }

    private static final class Cursor {
        final DataInputStream input;
        final int rows, columns;
        long remaining;
        int row = -1, column = -1;
        float value;
        boolean present;
        Cursor(DataInputStream input, long records, int rows, int columns) {
            this.input = input; this.remaining = records; this.rows = rows; this.columns = columns;
        }
        void next() throws IOException {
            if (remaining == 0) { present = false; return; }
            long nextRow = unsigned(input), nextColumn = unsigned(input);
            float nextValue = Float.intBitsToFloat(Integer.reverseBytes(input.readInt()));
            if (nextRow >= rows || nextColumn >= columns || nextRow < row
                    || (nextRow == row && nextColumn <= column) || nextValue == 0)
                throw new IOException("Original sparse writer order/domain differs; no duplicate, zero or repaired record admitted");
            row = (int) nextRow; column = (int) nextColumn; value = nextValue;
            remaining--; present = true;
        }
    }
}
