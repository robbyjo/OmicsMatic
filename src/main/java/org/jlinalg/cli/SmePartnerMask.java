/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.io.IOException;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.BitSet;

final class SmePartnerMask implements AutoCloseable {
    private final int variants;
    private final HdfFile file;
    private final Group include;
    private final Group exclude;

    record Selection(BitSet partners, int divisor, int ignoredOutOfRange) {}

    SmePartnerMask(Path path, int totalBimRows, String gxgGroup, String ldGroup) throws IOException {
        variants = totalBimRows;
        if (gxgGroup.equals(ldGroup)) throw new IOException("Choose separate gxg and LD group names");
        file = path == null ? null : new HdfFile(path.toFile());
        if (file == null) {
            include = null;
            exclude = null;
        } else {
            try {
                include = group(file, gxgGroup);
                exclude = group(file, ldGroup);
                if (include == null && exclude == null)
                    throw new IOException("No matching GxG or LD group in mask. Check --gxg-group and --ld-group");
            } catch (IOException | RuntimeException e) {
                file.close();
                throw e;
            }
        }
    }

    Selection select(int focal) throws IOException {
        if (focal < 0 || focal >= variants) throw new IOException("Focal index outside BIM");
        BitSet partners = new BitSet(variants);
        int ignored = 0;
        if (include == null) partners.set(0, variants);
        else ignored += apply(include, focal, partners, true);
        if (exclude != null) ignored += apply(exclude, focal, partners, false);
        // The original counts HDF5 mask members before clearing the focal SNP.
        int divisor = file == null ? variants - 1 : partners.cardinality();
        partners.clear(focal);
        return new Selection(partners, divisor, ignored);
    }

    private static Group group(Group start, String name) throws IOException {
        Group current = start;
        String normalized = name.startsWith("/") ? name.substring(1) : name;
        for (String segment : normalized.split("/", -1)) {
            if (segment.isBlank() || segment.equals(".") || segment.equals(".."))
                throw new IOException("Invalid HDF5 mask group name: " + name);
            var child = current.getChildren().get(segment);
            if (child == null) return null;
            if (!(child instanceof Group nested)) throw new IOException("Expected an HDF5 group at " + name);
            current = nested;
        }
        return current;
    }

    private int apply(Group group, int focal, BitSet partners, boolean value) throws IOException {
        var node = group.getChildren().get(Integer.toString(focal));
        if (!(node instanceof Dataset ds))
            throw new IOException("Missing zero-based focal dataset " + group.getPath() + "/" + focal);
        int[] dims = ds.getDimensions();
        if (dims.length != 1) throw new IOException("Expected a one-dimensional integer dataset at " + ds.getPath());
        if (dims[0] == 0) return 0;
        var entries = ds.getDataFlat();
        int ignored = 0;
        for (int i = 0; i < dims[0]; i++) {
            Object item = Array.get(entries, i);
            if (!(item instanceof Byte || item instanceof Short || item instanceof Integer || item instanceof Long))
                throw new IOException("Expected integer BIM positions at " + ds.getPath());
            long index = ((Number)item).longValue();
            if (index < 0 || index >= variants) ignored++;
            else partners.set((int)index, value);
        }
        return ignored;
    }

    @Override public void close() { if (file != null) file.close(); }
}
