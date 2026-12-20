/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Attribute;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.io.IOException;
import java.lang.reflect.Array;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import org.jlinalg.singlecell.ScanpyHighlyVariableGenes;
import org.jlinalg.singlecell.ScanpyHighlyVariableGenes.BatchMoments;

/** Streams the filtered P021 expression matrix. The cell_ranger procedure uses X, never raw/X. */
final class PgeH5ad {
    private static final int MAX_CELLS = 10_000_000;
    private static final int MAX_FEATURES = 1_000_000;
    private static final int MAX_BATCHES = 10_000;
    private static final int MAX_BATCH_FEATURES = 4_000_000;
    private static final long MAX_ENTRIES = 50_000_000_000L;
    private static final int TILE = 262_144;
    private static final int TEXT_TILE = 8192;

    private PgeH5ad() {}
    private record Batches(List<String> names, int[] codes) {}

    static ScanpyHighlyVariableGenes.Result select(Path path, ScanpyHighlyVariableGenes.Profile profile,
                                                   ScanpyHighlyVariableGenes.Options options) throws Exception {
        if (Files.notExists(path)) throw new NoSuchFileException(path.toString());
        if (!Files.isRegularFile(path)) throw new IOException("Supply a regular filtered H5AD file.");
        BatchMoments moments;
        try (var file = new HdfFile(path)) {
            Group x = group(file, "X");
            if (!"csr_matrix".equals(attribute(x, "encoding-type", "")))
                throw new IOException("Expected a canonical CSR matrix at /X.");
            Attribute attr = x.getAttribute("shape");
            Object shape = attr == null ? null : attr.getData();
            if (!(shape instanceof int[] || shape instanceof long[]) || Array.getLength(shape) != 2)
                throw new IOException("Expected an integer cells-by-features shape at /X.");
            long cells = Array.getLong(shape, 0), features = Array.getLong(shape, 1);
            if (cells < 1 || cells > MAX_CELLS || features < 1 || features > MAX_FEATURES)
                throw new IOException("Expected 1–10000000 cells and 1–1000000 features in filtered /X.");

            Dataset data = vector(x, "data"), indices = vector(x, "indices"), ptr = vector(x, "indptr");
            long entries = data.getSize();
            if (entries > Math.min(MAX_ENTRIES, cells * features) || indices.getSize() != entries
                    || ptr.getSize() != cells + 1)
                throw new IOException("CSR data, indices or indptr lengths conflict with /X shape or exceed capacity.");
            Class<?> type = data.getJavaType();
            if (type != float.class && type != double.class && type != Float.class && type != Double.class)
                throw new IOException("Expected float32 or float64 values in /X/data.");
            requireInteger(indices);
            requireInteger(ptr);

            Group var = group(file, "var");
            String key = attribute(var, "_index", "_index");
            List<String> genes = labels(vector(var, key), (int) features);
            Batches batches = batches(group(file, "obs"), (int) cells, (int) features);
            moments = new BatchMoments(genes, batches.names, type == float.class || type == Float.class);
            accumulate(data, indices, ptr, batches.codes, (int) features, moments);
            if (profile == ScanpyHighlyVariableGenes.Profile.SCANPY_1_9_3) {
                moments.beginSecondPass();
                accumulate(data, indices, ptr, batches.codes, (int) features, moments);
            }
        }
        return moments.select(profile, options);
    }

    private static Group group(Group parent, String key) throws IOException {
        if (parent.getChild(key) instanceof Group g) return g;
        throw new IOException("Missing H5AD group " + key + " under " + parent.getPath());
    }

    private static Dataset vector(Group parent, String key) throws IOException {
        if (parent.getChild(key) instanceof Dataset ds && ds.getDimensionsAsLong().length == 1
                && ds.getDimensionsAsLong()[0] >= 0 && ds.getDimensionsAsLong()[0] == ds.getSize()) return ds;
        throw new IOException("Expected a one-dimensional dataset " + key + " under " + parent.getPath());
    }

    private static String attribute(Group group, String key, String fallback) throws IOException {
        Attribute attr = group.getAttribute(key);
        if (attr == null) return fallback;
        Object value = attr.getData();
        if (value instanceof String[] array && array.length == 1) value = array[0];
        if (value instanceof String s && !s.isBlank() && s.indexOf('/') < 0) return s;
        throw new IOException("Invalid " + key + " attribute at " + group.getPath());
    }

    private static void requireInteger(Dataset ds) throws IOException {
        Class<?> type = ds.getJavaType();
        if (type != byte.class && type != short.class && type != int.class && type != long.class
                && type != Byte.class && type != Short.class && type != Integer.class && type != Long.class)
            throw new IOException("Expected integer codes or indices at " + ds.getPath());
    }

    private static String label(Object value, Dataset ds) throws IOException {
        if (value instanceof String s && !s.isBlank() && s.length() <= 4096
                && s.chars().noneMatch(Character::isISOControl)) return s;
        throw new IOException("Expected nonblank string identifiers without controls at " + ds.getPath());
    }

    private static List<String> labels(Dataset ds, int length) throws IOException {
        if (ds.getSize() != length) throw new IOException("Identifier count conflicts with shape at " + ds.getPath());
        var result = new ArrayList<String>(length);
        var unique = new HashSet<String>();
        long chars = 0;
        for (int start = 0; start < length; start += TEXT_TILE) {
            int n = Math.min(TEXT_TILE, length - start);
            Object block = slice(ds, start, n);
            for (int j = 0; j < n; j++) {
                String s = label(Array.get(block, j), ds);
                chars += s.length();
                if (chars > 32_000_000) throw new IOException("Identifiers exceed the H5AD label memory bound.");
                if (!unique.add(s)) throw new IOException("Duplicate identifier at " + ds.getPath());
                result.add(s);
            }
        }
        return result;
    }

    private static Batches batches(Group obs, int cells, int features) throws IOException {
        int max = Math.min(MAX_BATCHES, MAX_BATCH_FEATURES / features);
        int[] codes = new int[cells];
        if (obs.getChild("Source") instanceof Group cat) {
            Dataset values = vector(cat, "codes"), names = vector(cat, "categories");
            requireInteger(values);
            if (values.getSize() != cells || names.getSize() < 1 || names.getSize() > max)
                throw new IOException("Check /obs/Source code length and category count against the matrix and batch limits.");
            List<String> categories = labels(names, (int) names.getSize());
            var source = new Tiles(values);
            for (int i = 0; i < cells; i++) {
                long code = source.integer(i);
                if (code < 0 || code >= categories.size())
                    throw new IOException("Missing or out-of-range /obs/Source code at row " + (i + 1));
                codes[i] = (int) code;
            }
            return new Batches(categories, codes);
        }
        Dataset strings = vector(obs, "Source");
        if (strings.getSize() != cells) throw new IOException("/obs/Source length differs from /X rows.");
        var ids = new LinkedHashMap<String,Integer>();
        for (int start = 0; start < cells; start += TEXT_TILE) {
            int n = Math.min(TEXT_TILE, cells - start);
            Object block = slice(strings, start, n);
            for (int j = 0; j < n; j++) {
                String s = label(Array.get(block, j), strings);
                codes[start + j] = ids.computeIfAbsent(s, ignored -> ids.size());
                if (ids.size() > max) throw new IOException("Too many distinct /obs/Source labels for the feature count.");
            }
        }
        return new Batches(List.copyOf(ids.keySet()), codes);
    }

    private static Object slice(Dataset ds, long start, int length) throws IOException {
        if (Thread.currentThread().isInterrupted()) throw new IOException("H5AD reading interrupted.");
        Object block = ds.getDataFlat(new long[]{start}, new int[]{length});
        if (block == null || !block.getClass().isArray() || Array.getLength(block) != length)
            throw new IOException("Incomplete H5AD vector read at " + ds.getPath());
        return block;
    }

    /** A cursor per CSR vector keeps memory bounded even with more than 2^31 stored values. */
    private static final class Tiles {
        final Dataset dataset;
        long start, end;
        Object block;
        Tiles(Dataset dataset) { this.dataset = dataset; }

        int offset(long index) throws IOException {
            if (index < start || index >= end) {
                start = index;
                int n = (int) Math.min(TILE, dataset.getSize() - start);
                block = slice(dataset, start, n);
                end = start + n;
            }
            return (int) (index - start);
        }

        long integer(long index) throws IOException {
            int i = offset(index);
            if (block instanceof int[] values) return values[i];
            if (block instanceof long[] values) return values[i];
            if (block instanceof byte[] values) return values[i];
            if (block instanceof short[] values) return values[i];
            throw new IOException("Unsupported integer storage at " + dataset.getPath());
        }

        double expression(long index) throws IOException {
            int i = offset(index);
            if (block instanceof float[] values) return values[i];
            if (block instanceof double[] values) return values[i];
            throw new IOException("Unsupported expression storage at " + dataset.getPath());
        }
    }

    private static void accumulate(Dataset data, Dataset indices, Dataset ptr, int[] codes,
                                   int features, BatchMoments moments) throws IOException {
        var values = new Tiles(data);
        var columns = new Tiles(indices);
        var pointers = new Tiles(ptr);
        long start = pointers.integer(0), entries = data.getSize();
        if (start != 0 || pointers.integer(codes.length) != entries)
            throw new IOException("CSR pointers must start at zero and end at the /X/data length.");
        for (int row = 0; row < codes.length; row++) {
            long end = pointers.integer(row + 1);
            if (end < start || end > entries || end - start > features)
                throw new IOException("Invalid CSR pointers at row " + (row + 1));
            int batch = codes[row];
            moments.addCell(batch);
            long previous = -1;
            for (long pos = start; pos < end; pos++) {
                long gene = columns.integer(pos);
                if (gene <= previous || gene >= features)
                    throw new IOException("Require sorted, unique and in-range CSR feature indices at row " + (row + 1));
                double value = values.expression(pos);
                if (!Double.isFinite(value) || value < 0)
                    throw new IOException("Require finite nonnegative expression values at row " + (row + 1));
                moments.add(batch, (int) gene, value);
                previous = gene;
            }
            start = end;
        }
    }
}
