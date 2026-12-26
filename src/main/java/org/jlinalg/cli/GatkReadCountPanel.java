/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/**
 * Denoising fields of a GATK 4.7.0.0 HDF5SVDReadCountPanelOfNormals (format 7.0).
 * Training counts, sample filenames and command-line provenance are never loaded.
 * The file stores U transposed, with a whole eigensample per row in each chunk.
 */
record GatkReadCountPanel(int[] retained, double[] gc, double[] medians, double[][] vectors,
                          int available, String dictionary) {
    private static final String BASIS = "transposed_eigensamples_samples_by_intervals";
    private static final String SINGULAR = "singular_values";
    private static final String GC = "interval_gc_content";

    static GatkReadCountPanel read(Path file, List<GatkDenoise.Interval> intervals, int requested) throws IOException {
        if (requested < -1) throw new IOException("Expected a nonnegative eigensample count or -1 for all");
        try (HdfFile h = new HdfFile(file.toFile())) {
            double version = values(group(h, "/version"), "value", 1)[0];
            if (version != 7.0) throw new IOException("Unsupported read-count panel version " + version + ". Supply a GATK 7.0-format panel");
            String dictionary = strings(group(h, "/sequence_dictionary"), "value", 1)[0];
            if (!intervals(h, "/original_data/intervals", intervals.size()).equals(intervals))
                throw new IOException("Case intervals must exactly match the panel's original intervals in order");
            List<GatkDenoise.Interval> filtered = intervals(h, "/panel/intervals", intervals.size());
            int[] retained = new int[filtered.size()];
            for (int i = 0, j = 0; i < retained.length; i++) {
                while (j < intervals.size() && !filtered.get(i).equals(intervals.get(j))) j++;
                if (j == intervals.size()) throw new IOException("Panel intervals must be an ordered subset of original intervals");
                retained[i] = j++;
            }

            Group original = group(h, "/original_data"), panel = group(h, "/panel");
            double[] gc = original.getChildren().containsKey(GC) ? values(original, GC, intervals.size()) : null;
            if (gc != null) for (double x : gc) if (x < 0 || x > 1)
                throw new IOException("Panel interval_gc_content must be between 0 and 1");
            double[] medians = values(panel, "interval_fractional_medians", retained.length);
            for (double median : medians) if (median <= 0)
                throw new IOException("Panel interval_fractional_medians must be positive");

            // The official writer omits both SVD fields for a single normal or zero requested components.
            if (!panel.getChildren().containsKey(BASIS) && !panel.getChildren().containsKey(SINGULAR))
                return new GatkReadCountPanel(retained, gc, medians, new double[0][], 0, dictionary);
            Group basis = group(h, "/panel/" + BASIS);
            int available = count(basis, "num_rows", retained.length);
            int columns = count(basis, "num_columns", retained.length);
            int chunks = count(basis, "num_chunks", available);
            if (columns != retained.length || basis.getChildren().size() != 3L + chunks)
                throw new IOException("Invalid eigensample column or chunk count in panel");
            for (double x : values(panel, SINGULAR, available)) if (x <= 0)
                throw new IOException("Panel singular_values must be positive");
            int used = requested == -1 ? available : Math.min(available, requested);
            double[][] vectors = new double[used][];
            int index = 0;
            for (int i = 0; i < chunks; i++) {
                Dataset chunk = dataset(basis, "chunk_" + i);
                int[] dims = chunk.getDimensions();
                if (dims.length != 2 || dims[0] < 1 || dims[0] > available - index || dims[1] != columns)
                    throw new IOException("Invalid eigensample dimensions at " + chunk.getPath());
                // Even discarded rows must be valid. Bound extra working storage to a single row.
                for (int row = 0; row < dims[0]; row++, index++) {
                    double[] vector = doubles(chunk, chunk.getDataFlat(new long[]{row, 0}, new int[]{1, columns}), columns);
                    if (index < used) vectors[index] = vector;
                }
            }
            if (index != available) throw new IOException("Eigensample chunks contain fewer rows than num_rows");
            return new GatkReadCountPanel(retained, gc, medians, vectors, available, dictionary);
        } catch (RuntimeException ex) {
            throw new IOException("Cannot decode read-count panel. Supply a complete GATK 7.0-format HDF5 panel", ex);
        }
    }

    /** Shared HDF5Utils interval layout for read-count files and both panel interval lists. */
    static List<GatkDenoise.Interval> intervals(HdfFile file, String group) throws IOException {
        try {
            return intervals(file, group, Integer.MAX_VALUE);
        } catch (RuntimeException ex) {
            throw new IOException("Cannot decode GATK HDF5 intervals at " + group, ex);
        }
    }

    private static List<GatkDenoise.Interval> intervals(HdfFile file, String path, int max) throws IOException {
        Group group = group(file, path);
        Dataset coordinates = dataset(group, "transposed_index_start_end");
        int[] dims = coordinates.getDimensions();
        if (dims.length != 2 || dims[0] != 3 || dims[1] < 1 || dims[1] > max)
            throw new IOException("Expected 3 rows and one column per interval at " + coordinates.getPath());
        String[] names = strings(group, "indexed_contig_names", dims[1]);
        if (new HashSet<>(Arrays.asList(names)).size() != names.length)
            throw new IOException("Duplicate GATK contig names at " + path);
        List<GatkDenoise.Interval> result = new ArrayList<>();
        int previous = -1, lastEnd = 0;
        for (int offset = 0; offset < dims[1]; ) {
            int size = Math.min(65536, dims[1] - offset);
            double[] block = doubles(coordinates, coordinates.getDataFlat(new long[]{0, offset}, new int[]{3, size}), 3 * size);
            for (int i = 0; i < size; i++) {
                int contig = integer(block[i], 0, names.length - 1, path);
                int start = integer(block[size + i], 1, Integer.MAX_VALUE, path);
                int end = integer(block[2 * size + i], start, Integer.MAX_VALUE, path);
                // Each interval group independently indexes its contigs in first-observed order.
                if (contig != previous + 1 && (contig != previous || start <= lastEnd))
                    throw new IOException("Unsorted or overlapping GATK intervals at " + path);
                result.add(new GatkDenoise.Interval(names[contig], start, end));
                previous = contig;
                lastEnd = end;
            }
            offset += size;
        }
        if (previous != names.length - 1) throw new IOException("Unused contig names at " + path);
        return result;
    }

    private static int count(Group group, String key, int max) throws IOException {
        // HDF5File.makeDouble encodes scalar fields as length-one arrays of doubles.
        return integer(values(group, key, 1)[0], 1, max, key);
    }

    static int integer(double value, int min, int max, String path) throws IOException {
        if (value < min || value > max || value != Math.rint(value))
            throw new IOException("Invalid integer coordinate, index or dimension at " + path);
        return (int) value;
    }

    private static double[] values(Group group, String name, int size) throws IOException {
        Dataset d = dataset(group, name);
        if (!Arrays.equals(d.getDimensions(), new int[]{size}))
            throw new IOException("Expected a vector of length " + size + " at " + d.getPath());
        return doubles(d, d.getDataFlat(), size);
    }

    static double[] doubles(Dataset d, Object data, int size) throws IOException {
        if (!(data instanceof double[] values) || values.length != size)
            throw new IOException("Expected 64-bit floating-point data at " + d.getPath());
        for (double x : values) if (!Double.isFinite(x))
            throw new IOException("Nonfinite value at " + d.getPath());
        return values;
    }

    static String[] strings(Group group, String name, int max) throws IOException {
        Dataset d = dataset(group, name);
        int[] dims = d.getDimensions();
        if (dims.length != 1 || dims[0] < 1 || dims[0] > max ||
                !(d.getDataFlat() instanceof String[] text) || text.length != dims[0])
            throw new IOException("Invalid string vector at " + d.getPath());
        for (String s : text) if (s == null || s.isBlank())
            throw new IOException("Empty string at " + d.getPath());
        return text;
    }

    static Group group(HdfFile file, String path) throws IOException {
        Group current = file;
        for (String name : path.split("/")) if (!name.isEmpty()) {
            Node node = current.getChildren().get(name);
            if (!(node instanceof Group child) || node.isLink())
                throw new IOException("Expected an embedded GATK HDF5 group at " + path);
            current = child;
        }
        return current;
    }

    static Dataset dataset(Group group, String name) throws IOException {
        Node node = group.getChildren().get(name);
        if (!(node instanceof Dataset d) || node.isLink() || d.isEmpty())
            throw new IOException("Missing or invalid GATK HDF5 dataset " + name + " in " + group.getPath());
        return d;
    }
}
