/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;
import java.util.StringTokenizer;

/** Canonical CSR for the cell graphs and rectangular neighbourhood membership input. */
record MilopyMatrix(int rows, int columns, int[] offsets, int[] indices, double[] values) {
    private record Header(int rows, int columns, int entries, boolean pattern, boolean symmetric) {}

    static MilopyMatrix read(Path path, int rows, int columns) throws IOException {
        return read(path, rows, columns, false);
    }

    /** Preserve structural zero-distance edges when a kNN consumer uses stored entries. */
    static MilopyMatrix read(Path path, int rows, int columns, boolean keepZeros) throws IOException {
        int[] offsets = new int[Math.addExact(rows, 1)];
        Header header;
        try (var in = FollowupSupport.textReader(path)) {
            header = header(in);
            if (header.rows != rows || header.columns != columns)
                throw new IOException("Matrix dimensions must match its supplied axes of " + rows + " by " + columns);
            visit(in, header, (r, c, v) -> offsets[r + 1] = Math.incrementExact(offsets[r + 1]));
        }
        for (int i = 1; i < offsets.length; i++) offsets[i] = Math.addExact(offsets[i], offsets[i - 1]);
        int entries = offsets[rows];
        long[] order = new long[entries];
        double[] raw = new double[entries];
        int[] next = offsets.clone();
        try (var in = FollowupSupport.textReader(path)) {
            if (!header(in).equals(header)) throw new IOException("Matrix header changed between reads");
            visit(in, header, (r, c, v) -> {
                int slot = next[r]++;
                if (slot >= offsets[r + 1]) throw new IOException("Matrix row length changed between reads");
                order[slot] = ((long) c << 32) | slot;
                raw[slot] = v;
            });
        }
        int[] indices = new int[entries];
        double[] data = new double[entries];
        int[] resultOffsets = new int[rows + 1];
        int written = 0;
        for (int r = 0; r < rows; r++) {
            if (next[r] != offsets[r + 1]) throw new IOException("Matrix row length changed between reads");
            Arrays.sort(order, offsets[r], offsets[r + 1]);
            int j = offsets[r];
            while (j < offsets[r + 1]) {
                int column = (int) (order[j] >>> 32);
                double total = 0;
                do {
                    total += raw[(int) order[j++]];
                } while (j < offsets[r + 1] && (int) (order[j] >>> 32) == column);
                if (!Double.isFinite(total)) throw new IOException("Nonfinite summed matrix entry");
                if (keepZeros || total != 0) {
                    indices[written] = column;
                    data[written++] = total;
                }
            }
            resultOffsets[r + 1] = written;
        }
        return new MilopyMatrix(rows, columns, resultOffsets,
                written == entries ? indices : Arrays.copyOf(indices, written),
                written == entries ? data : Arrays.copyOf(data, written));
    }

    private interface Entry { void accept(int row, int column, double value) throws IOException; }

    private static Header header(BufferedReader in) throws IOException {
        String line = in.readLine();
        if (line == null) throw new IOException("Missing Matrix Market header");
        String[] fields = line.replace("\ufeff", "").trim().toLowerCase(Locale.ROOT).split("\\s+");
        if (fields.length != 5 || !fields[0].equals("%%matrixmarket") || !fields[1].equals("matrix")
                || !fields[2].equals("coordinate") || !(fields[3].equals("integer") || fields[3].equals("real") || fields[3].equals("pattern"))
                || !(fields[4].equals("general") || fields[4].equals("symmetric")))
            throw new IOException("Supply a real, integer or pattern Matrix Market coordinate matrix (general or symmetric)");
        line = nextLine(in);
        if (line == null) throw new IOException("Missing Matrix Market dimensions");
        String[] shape = line.split("\\s+");
        if (shape.length != 3) throw new IOException("Expected row count, column count and entry count");
        int r = Integer.parseInt(shape[0]), c = Integer.parseInt(shape[1]), n = Integer.parseInt(shape[2]);
        boolean symmetric = fields[4].equals("symmetric");
        if (r < 0 || c < 0 || n < 0 || (symmetric && r != c)) throw new IOException("Invalid Matrix Market dimensions");
        return new Header(r, c, n, fields[3].equals("pattern"), symmetric);
    }

    private static String nextLine(BufferedReader in) throws IOException {
        for (String line; (line = in.readLine()) != null;) {
            line = line.strip();
            if (!line.isEmpty() && !line.startsWith("%")) return line;
        }
        return null;
    }

    private static void visit(BufferedReader in, Header h, Entry entry) throws IOException {
        for (int i = 0; i < h.entries; i++) {
            String line = nextLine(in);
            if (line == null) throw new IOException("Fewer matrix entries than declared");
            var tokens = new StringTokenizer(line);
            if (tokens.countTokens() != (h.pattern ? 2 : 3)) throw new IOException("Malformed matrix entry " + (i + 1));
            int r = Integer.parseInt(tokens.nextToken()) - 1;
            int c = Integer.parseInt(tokens.nextToken()) - 1;
            double value = h.pattern ? 1 : Double.parseDouble(tokens.nextToken());
            if (r < 0 || r >= h.rows || c < 0 || c >= h.columns || !Double.isFinite(value))
                throw new IOException("Invalid matrix index or value at entry " + (i + 1));
            entry.accept(r, c, value);
            if (h.symmetric && r != c) entry.accept(c, r, value);
        }
        if (nextLine(in) != null) throw new IOException("More matrix entries than declared");
    }
}
