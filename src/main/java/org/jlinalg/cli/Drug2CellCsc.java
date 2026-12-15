/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.file.Files;
import java.nio.file.Path;

/** Reorders stored entries by row, retaining explicit zeros and duplicate indices. */
final class Drug2CellCsc implements AutoCloseable {
    private static final int BYTES = Integer.BYTES + Double.BYTES;
    private final long[] offsets;
    private int[] columns;
    private double[] values;
    private Path file;
    private RandomAccessFile spill;

    Drug2CellCsc(Path dir, int cells, long[] pointers, Drug2CellH5ad.Vector rows, Drug2CellH5ad.Vector data) throws IOException {
        offsets = new long[cells+1];
        long count = pointers[pointers.length-1];
        for (long p = 0; p < count; p++) offsets[rows.index(p,cells)+1]++;
        for (int r = 0; r < cells; r++) offsets[r+1] += offsets[r];
        long[] next = offsets.clone();
        long bytes = Math.multiplyExact(count, BYTES);
        try {
            if (bytes <= Math.min(128L << 20, Runtime.getRuntime().maxMemory()/8)) {
                columns = new int[(int)count];
                values = new double[(int)count];
            } else {
                file = Files.createTempFile(dir, "csc-rows-", ".tmp");
                spill = new RandomAccessFile(file.toFile(), "rw");
                spill.setLength(bytes);
            }
            ByteBuffer record = ByteBuffer.allocate(BYTES);
            for (int g = 0; g < pointers.length-1; g++) {
                for (long p = pointers[g]; p < pointers[g+1]; p++) {
                    long dest = next[rows.index(p,cells)]++;
                    double value = data.number(p).doubleValue();
                    if (spill == null) {
                        columns[(int)dest] = g;
                        values[(int)dest] = value;
                    } else {
                        record.clear();
                        record.putInt(g).putDouble(value);
                        spill.seek(dest * BYTES);
                        spill.write(record.array());
                    }
                }
            }
        } catch (IOException | RuntimeException ex) {
            close();
            throw ex;
        }
    }
    void visit(String[] cells, Drug2CellMatrix.Rows receiver) throws IOException {
        if (spill != null) spill.seek(0);
        ByteBuffer buffer = ByteBuffer.allocate(BYTES * 4096);
        for (int i = 0; i < cells.length; i++) {
            int n = Math.toIntExact(offsets[i+1] - offsets[i]);
            int[] col = new int[n];
            double[] x = new double[n];
            if (spill == null) {
                System.arraycopy(columns, (int)offsets[i], col, 0, n);
                System.arraycopy(values, (int)offsets[i], x, 0, n);
            } else {
                for (int j = 0; j < n;) {
                    int chunk = Math.min(n-j, buffer.capacity()/BYTES);
                    spill.readFully(buffer.array(), 0, chunk*BYTES);
                    buffer.rewind();
                    for (int k = 0; k < chunk; k++, j++) {
                        col[j] = buffer.getInt();
                        x[j] = buffer.getDouble();
                    }
                }
            }
            receiver.accept(cells[i], col, x);
        }
    }
    @Override public void close() throws IOException {
        try { if (spill != null) spill.close(); }
        finally { if (file != null) Files.deleteIfExists(file); }
    }
}
