/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.*;
import java.io.IOException;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.*;

/** Reads AnnData axes, dense matrices and CSR/CSC arrays without densifying expression counts. */
final class CellrankData implements AutoCloseable {
    final HdfFile file;
    final String[] cells, genes;

    CellrankData(Path path) throws IOException {
        file = new HdfFile(path);
        try {
            cells = axis("obs");
            genes = axis("var");
        } catch (RuntimeException | IOException e) { file.close(); throw e; }
    }
    public void close() { file.close(); }

    Node node(String path) {
        Node current = file;
        for (String part : path.split("/")) {
            if (!(current instanceof Group group)) return null;
            current = group.getChild(part);
            if (current == null) return null;
        }
        return current;
    }

    String[] axis(String path) throws IOException {
        if (!(node(path) instanceof Group frame)) throw new IOException("Missing AnnData axis " + path);
        Object[] values = GsMapObs.index(frame);
        String[] ids = new String[values.length];
        Set<String> unique = new HashSet<>();
        for (int i=0; i<ids.length; i++) {
            if (values[i] == null) throw new IOException("Missing label in " + path);
            ids[i] = values[i].toString();
            if (ids[i].isEmpty() || !unique.add(ids[i])) throw new IOException("Empty or duplicate identifier in " + path + " at position " + i);
        }
        if (ids.length == 0) throw new IOException("Empty AnnData axis " + path);
        return ids;
    }

    interface Entry { void accept(int row, int column, double value) throws IOException; }
    Matrix matrix(String path) throws IOException {
        Node n = node(path);
        if (n == null) throw new VariantScoreAnalysis.Unavailable("Missing H5AD matrix " + path + ". Restore the required layer or graph");
        return new Matrix(n);
    }

    static final class Matrix {
        final int rows, cols;
        final String encoding;
        final Dataset dense, values, indices;
        final long[] pointers;
        final boolean csr;

        Matrix(Node n) throws IOException {
            long[] shape;
            if (n instanceof Dataset ds) {
                shape = ds.getDimensionsAsLong();
                dense = ds; values = indices = null; pointers = null; csr = false; encoding = "dense";
            } else if (n instanceof Group g) {
                encoding = SawH5adCells.stringAttribute(g,"encoding-type","h5sparse_format");
                csr = encoding.equals("csr_matrix") || encoding.equals("csr");
                if (!csr && !encoding.equals("csc_matrix") && !encoding.equals("csc"))
                    throw new IOException("Unsupported sparse encoding in " + n.getPath());
                Attribute a = g.getAttribute("shape");
                if (a == null) a = g.getAttribute("h5sparse_shape");
                if (a == null) throw new IOException("Missing sparse matrix shape in " + n.getPath());
                shape = SawCellSummary.indices(a.getData()); dense = null;
                if (!(g.getChild("indptr") instanceof Dataset ptr) || !(g.getChild("data") instanceof Dataset v)
                        || !(g.getChild("indices") instanceof Dataset ix)) throw new IOException("Incomplete sparse matrix " + n.getPath());
                pointers = SawCellSummary.indices(ptr.getDataFlat()); values = v; indices = ix;
            } else throw new IOException("Unsupported matrix type in " + n.getPath());
            if (shape.length != 2 || shape[0] <= 0 || shape[1] <= 0 || shape[0] > Integer.MAX_VALUE || shape[1] > Integer.MAX_VALUE)
                throw new IOException("Expected a nonempty two-dimensional matrix at " + n.getPath());
            rows = (int)shape[0]; cols = (int)shape[1];
            if (dense == null) {
                long nnz = SawNativeGef.vectorSize(values);
                if (pointers.length != (long)(csr ? rows : cols) + 1 || pointers[0] != 0 ||
                        pointers[pointers.length-1] != nnz || SawNativeGef.vectorSize(indices) != nnz)
                    throw new IOException("Sparse pointers disagree with the stored entries at " + n.getPath());
                for (int i=1;i<pointers.length;i++) if (pointers[i] < pointers[i-1]) throw new IOException("Decreasing sparse pointers");
            }
        }

        void shape(int n, int p) throws IOException {
            if (rows != n || cols != p) throw new IOException("Matrix dimensions " + rows + " × " + cols + " disagree with expected " + n + " × " + p);
        }

        void visit(boolean includeStoredZero, Entry consumer) throws IOException {
            visit(includeStoredZero, false, consumer);
        }

        boolean float32() {
            return (dense == null ? values : dense).getJavaType() == float.class;
        }

        double[] selectedMeans(int[] selected, int count) throws IOException {
            boolean single = float32();
            int[] columns = new int[count];
            for (int gene = 0; gene < selected.length; gene++) {
                if (selected[gene] >= 0) columns[selected[gene]] = gene;
            }
            double[] means = new double[rows];
            if (dense != null) {
                int step = Math.max(1, 524288 / cols);
                double[] oneCell = rows == 1 ? new double[count] : null;
                for (int first = 0; first < rows; first += step) {
                    int size = Math.min(step, rows - first);
                    Object block = dense.getDataFlat(new long[]{first,0}, new int[]{size,cols});
                    for (int r = 0; r < size; r++) {
                        double sum = 0;
                        for (int rank = 0; rank < count; rank++) {
                            double value = number(block, r * cols + columns[rank]);
                            if (oneCell != null) oneCell[rank] = value;
                            else sum = cast(sum + value, single);
                        }
                        // Advanced column selection produces a Fortran-order NumPy array.
                        if (oneCell != null) sum = NumpyReduction.pairwise(oneCell, 0, count, single);
                        means[first + r] = cast(sum / count, single);
                    }
                }
                return means;
            }
            var ix = new Window(indices);
            var val = new Window(values);
            double factor = cast(1.0 / count, single);
            if (!csr) {
                // A CSC row sum is a matvec over selected columns, visited in ranking order.
                for (int col : columns) {
                    for (long k = pointers[col]; k < pointers[col + 1]; k++) {
                        int row = index(ix.at(k), rows);
                        means[row] = cast(means[row] + cast(val.at(k) * factor, single), single);
                    }
                }
                return means;
            }
            double[] stored = new double[count];
            boolean integral = !single && values.getJavaType() != double.class;
            for (int row = 0; row < rows; row++) {
                int n = 0;
                // SciPy's dtype conversion sorts/combines integer CSR entries on the sliced axis.
                Map<Integer,Double> converted = integral ? new TreeMap<>() : null;
                for (long k = pointers[row]; k < pointers[row + 1]; k++) {
                    int rank = selected[index(ix.at(k), cols)];
                    if (rank < 0) continue;
                    double value = val.at(k);
                    if (converted != null) converted.merge(rank, value, Double::sum);
                    else {
                        if (n == stored.length) stored = Arrays.copyOf(stored, Math.addExact(n, Math.max(1, n / 2)));
                        stored[n++] = cast(value * factor, single);
                    }
                }
                if (converted != null) for (double value : converted.values()) stored[n++] = value * factor;
                // SciPy CSR scales each stored entry before its NumPy reduceat row sum.
                means[row] = NumpyReduction.reduceAt(stored, n, single);
            }
            return means;
        }

        private static int index(double value, int limit) throws IOException {
            if (value < 0 || value >= limit || value != (int)value) throw new IOException("Invalid sparse matrix index");
            return (int)value;
        }

        static double cast(double value, boolean single) { return single ? (float)value : value; }

        void visitGraph(Entry consumer) throws IOException {
            // scipy keeps float64 CSR storage order when no conversion is needed.
            boolean preserve = csr && values.getJavaType() == double.class;
            visit(true, preserve, consumer);
        }

        private void visit(boolean includeStoredZero, boolean preserve, Entry consumer) throws IOException {
            if (dense != null) {
                int step = Math.max(1, 524288 / cols);
                for (int first=0; first<rows;) {
                    int count = Math.min(step,rows-first);
                    Object block = dense.getDataFlat(new long[]{first,0},new int[]{count,cols});
                    for (int r=0;r<count;r++) for (int c=0;c<cols;c++) {
                        double v=number(block,r*cols+c);
                        if (v != 0) consumer.accept(first+r,c,v);
                    }
                    first += count;
                }
                return;
            }
            var vi = new Window(indices); var vd = new Window(values);
            int minor = csr ? cols : rows;
            for (int major=0;major<pointers.length-1;major++) {
                long lo=pointers[major],hi=pointers[major+1]; int last=-1;
                boolean ordered=true;
                for (long k=lo;k<hi;k++) {
                    double index = vi.at(k);
                    if (index < 0 || index >= minor || index != (int)index) throw new IOException("Invalid sparse matrix index");
                    int c=(int)index;
                    if (c<=last) ordered=false;
                    last=c;
                }
                if (ordered) {
                    for (long k=lo;k<hi;k++) emit(consumer,includeStoredZero,major,(int)vi.at(k),vd.at(k));
                } else {
                    Map<Integer,Double> sum = preserve ? new LinkedHashMap<>() : new TreeMap<>();
                    for (long k=lo;k<hi;k++) {
                        int c=(int)vi.at(k);
                        if (includeStoredZero && sum.containsKey(c))
                            throw new IOException("Duplicate sparse graph edge. Combine duplicates in the adjacency matrix before fitting");
                        sum.merge(c,vd.at(k),Double::sum);
                    }
                    for (var e:sum.entrySet()) emit(consumer,includeStoredZero,major,e.getKey(),e.getValue());
                }
            }
        }
        private void emit(Entry target, boolean keep, int major, int minor, double v) throws IOException {
            if (v != 0 || keep) target.accept(csr ? major : minor,csr ? minor : major,v);
        }
    }
    private static final class Window {
        final Dataset ds;
        final long size;
        long start=-1,end=-1;
        Object data;
        Window(Dataset ds) throws IOException { this.ds=ds; size=SawNativeGef.vectorSize(ds); }
        double at(long index) {
            if (index<start || index>=end) {
                start=(index/262144)*262144;
                int length=(int)Math.min(262144,size-start);
                data=ds.getDataFlat(new long[]{start},new int[]{length}); end=start+length;
            }
            return number(data,(int)(index-start));
        }
    }
    static double number(Object data, int i) {
        if (data instanceof double[] v) return v[i];
        if (data instanceof float[] v) return v[i];
        if (data instanceof int[] v) return v[i];
        if (data instanceof long[] v) return v[i];
        if (data instanceof short[] v) return v[i];
        if (data instanceof byte[] v) return v[i];
        if (data instanceof boolean[] v) return v[i] ? 1 : 0;
        return ((Number)Array.get(data,i)).doubleValue();
    }
}
