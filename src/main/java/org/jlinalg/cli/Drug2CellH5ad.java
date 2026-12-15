/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.*;
import java.io.IOException;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.*;

final class Drug2CellH5ad implements Drug2CellMatrix {
    private static final int TILE = 262144;
    private final HdfFile hdf;
    private final String path;
    private final String[] cells, genes;
    private final Dataset values, indices;
    private final long[] pointers;
    private final boolean csc;
    private Drug2CellCsc transpose;

    static Drug2CellH5ad open(Path file, String layer, boolean raw, List<String> warnings) throws IOException {
        var hdf = new HdfFile(file);
        try { return new Drug2CellH5ad(hdf, layer, raw, warnings); }
        catch (IOException | RuntimeException ex) { hdf.close(); throw ex; }
    }

    private Drug2CellH5ad(HdfFile hdf, String layer, boolean raw, List<String> warnings) throws IOException {
        this.hdf = hdf;
        if (layer != null && (raw || layer.isBlank() || layer.contains("/") || layer.equals(".") || layer.equals("..")))
            throw new IOException("Select a named layer or --use-raw true");
        boolean actualRaw = raw && hdf.getChild("raw") instanceof Group;
        if (raw && !actualRaw) warnings.add("The H5AD has no raw group. Scoring used X, following Drug2Cell.");
        path = layer == null ? (actualRaw ? "/raw/X" : "/X") : "/layers/" + layer;
        cells = axis("/obs");
        genes = axis(actualRaw ? "/raw/var" : "/var");
        Node node = hdf.getByPath(path);
        long[] shape;
        if (node instanceof Dataset dense) {
            values = dense;
            indices = null;
            pointers = null;
            csc = false;
            shape = dense.getDimensionsAsLong();
        } else if (node instanceof Group group) {
            String format = SawH5adCells.stringAttribute(group, "encoding-type", "h5sparse_format");
            csc = switch (format) {
                case "csr", "csr_matrix" -> false;
                case "csc", "csc_matrix" -> true;
                default -> throw new IOException("Unsupported sparse matrix encoding " + format);
            };
            Attribute sa = group.getAttribute("shape");
            if (sa == null) sa = group.getAttribute("h5sparse_shape");
            if (sa == null) throw new IOException("Missing sparse shape at " + path);
            shape = SawCellSummary.indices(sa.getData());
            values = dataset(group, "data");
            indices = dataset(group, "indices");
            Dataset ptr = dataset(group, "indptr");
            long size = SawNativeGef.vectorSize(values);
            if (SawNativeGef.vectorSize(indices) != size || SawNativeGef.vectorSize(ptr) != 1L + (csc ? genes.length : cells.length))
                throw new IOException("Sparse index, pointer and data lengths disagree with the selected axes");
            pointers = SawCellSummary.indices(ptr.getDataFlat());
            if (pointers[0] != 0 || pointers[pointers.length-1] != size)
                throw new IOException("Sparse pointers disagree with stored values");
            for (int i = 1; i < pointers.length; i++) if (pointers[i] < pointers[i-1]) throw new IOException("Decreasing sparse pointer");
        } else throw new IOException("Missing expression matrix at " + path);
        if (!Arrays.equals(shape, new long[]{cells.length, genes.length})) throw new IOException("Matrix shape differs from obs and var axes");
        if (genes.length == 0) throw new IOException("Selected expression matrix has no genes");
    }

    public String[] genes() { return genes; }
    public boolean sparse() { return indices != null; }
    public boolean float32() { return values.getJavaType() == Float.TYPE || values.getJavaType() == Float.class; }
    public String location() { return path; }

    private String[] axis(String name) throws IOException {
        if (!(hdf.getByPath(name) instanceof Group frame)) throw new IOException("Expected an AnnData frame at " + name);
        Object[] axis = GsMapObs.index(frame);
        var names = new String[axis.length];
        for (int i = 0; i < names.length; i++) {
            if (axis[i] == null || axis[i].toString().isEmpty()) throw new IOException("Empty identifier in " + name);
            names[i] = axis[i].toString();
        }
        return names;
    }
    private static Dataset dataset(Group g, String name) throws IOException {
        if (g.getChild(name) instanceof Dataset ds) return ds;
        throw new IOException("Missing " + g.getPath() + "/" + name);
    }

    void prepare(Path dir) throws IOException {
        if (csc) transpose = new Drug2CellCsc(dir, cells.length, pointers, new Vector(indices), new Vector(values));
    }

    @Override public double[] geneMeans() throws IOException {
        if (!csc) return Drug2CellMatrix.super.geneMeans();
        // SciPy reduces a CSC column in its stored order before dividing by the cell count.
        double[] result = new double[genes.length];
        var data = new Vector(values);
        for (int g = 0; g < genes.length; g++) {
            long start = pointers[g];
            double[] column = new double[Math.toIntExact(pointers[g+1] - start)];
            for (int j = 0; j < column.length; j++) column[j] = data.number(start+j).doubleValue();
            result[g] = Drug2CellNative.cscColumnMean(column, cells.length, float32());
        }
        return result;
    }
    public void visit(Rows receiver) throws IOException {
        if (csc) { transpose.visit(cells, receiver); return; }
        if (sparse()) {
            var cols = new Vector(indices);
            var data = new Vector(values);
            for (int i = 0; i < cells.length; i++) {
                long first = pointers[i];
                int length = Math.toIntExact(pointers[i+1] - first);
                int[] col = new int[length];
                double[] x = new double[length];
                for (int j = 0; j < length; j++) {
                    col[j] = cols.index(first + j, genes.length);
                    x[j] = data.number(first + j).doubleValue();
                }
                receiver.accept(cells[i], col, x);
            }
        } else {
            int block = Math.max(1, TILE / genes.length);
            for (int i = 0; i < cells.length;) {
                int n = Math.min(block, cells.length - i);
                Object data = values.getDataFlat(new long[]{i, 0}, new int[]{n, genes.length});
                for (int j = 0; j < n; j++) {
                    double[] x = new double[genes.length];
                    for (int k = 0; k < x.length; k++) x[k] = Array.getDouble(data, j*x.length + k);
                    receiver.accept(cells[i+j], null, x);
                }
                i += n;
            }
        }
    }
    @Override public void close() throws IOException {
        try { if (transpose != null) transpose.close(); }
        finally { hdf.close(); }
    }

    static final class Vector {
        private final Dataset data;
        private final long length;
        private long start, end;
        private Object tile;
        Vector(Dataset data) { this.data = data; this.length = data.getSize(); }
        Number number(long pos) throws IOException {
            if (pos < start || pos >= end) {
                start = pos;
                int n = (int)Math.min(TILE, length - pos);
                tile = data.getDataFlat(new long[]{start}, new int[]{n});
                end = start + n;
            }
            if (Array.get(tile, (int)(pos - start)) instanceof Number x) return x;
            throw new IOException("Expected numeric H5AD data at " + data.getPath());
        }
        int index(long pos, int limit) throws IOException {
            long n = SawCellSummary.integer(number(pos));
            if (n < 0 || n >= limit) throw new IOException("Sparse index outside the matrix axis at entry " + pos);
            return (int)n;
        }
    }
}
