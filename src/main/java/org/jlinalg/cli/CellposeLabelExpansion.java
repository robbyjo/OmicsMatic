/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Two separable exact squared Euclidean distance transforms; ties prefer lower x, then y. */
final class CellposeLabelExpansion {
    private CellposeLabelExpansion() {}

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path file = CellposeCli.file(options, "labels");
        int page = FollowupSupport.integer(options, "plane", 1, 1, Integer.MAX_VALUE);
        double radius = FollowupSupport.finite(FollowupSupport.required(options, "distance"), "distance");
        if (radius < 0) throw new IOException("Supply a nonnegative expansion distance in pixels");
        var mask = CellProfilerTiff.read(file, page);
        int w = mask.width(), h = mask.height();
        int[] labels = new int[Math.multiplyExact(w, h)];
        double[] row = new double[w];
        long max = 0, foreground = 0;
        for (int y = 0; y < h; y++) {
            mask.sampleRow(y, row);
            for (int x = 0; x < w; x++) {
                long label = CellposeMaskComparison.label(row[x], x, y);
                labels[y*w+x] = (int) label;
                max = Math.max(label, max);
                if (label != 0) foreground++;
            }
        }
        long added = radius == 0 || foreground == 0 ? 0 : expand(labels, w, h, radius);
        Path target = dir.resolve("expanded.tif");
        write(target, labels, w, h, max);
        manifest.put("labels_sha256", FollowupSupport.hash(file));
        manifest.put("plane", page);
        manifest.put("distance_pixels", radius);
        manifest.put("foreground_pixels_before", foreground);
        manifest.put("pixels_added", added);
        manifest.put("mask_sha256", FollowupSupport.hash(target));
        if (foreground == 0) warnings.add("The input mask is empty. Expansion added no pixels. Verify the selected plane.");
    }

    static long expand(int[] labels, int w, int h, double radius) {
        int[] nearestY = new int[labels.length], last = new int[w];
        Arrays.fill(last, -1);
        for (int y = 0; y < h; y++) {
            for (int x = 0; x < w; x++) {
                int i = y*w+x;
                if (labels[i] != 0) last[x] = y;
                nearestY[i] = last[x];
            }
        }
        Arrays.fill(last, -1);
        for (int y = h - 1; y >= 0; y--) {
            for (int x = 0; x < w; x++) {
                int i = y*w+x;
                if (labels[i] != 0) last[x] = y;
                if (last[x] >= 0 && (nearestY[i] < 0 || last[x] - y < y - nearestY[i])) nearestY[i] = last[x];
            }
        }
        int[] sites = new int[w];
        long[] starts = new long[w], heights = new long[w];
        long added = 0;
        for (int y = 0; y < h; y++) {
            int count = 0, offset = y*w;
            for (int q = 0; q < w; q++) {
                int near = nearestY[offset + q];
                if (near < 0) continue;
                long dy = (long)y-near;
                heights[q] = dy*dy + (long)q*q;
                long start = Long.MIN_VALUE;
                while (count > 0) {
                    int p = sites[count-1];
                    // First integer where the new parabola is strictly better.
                    start = Math.floorDiv(heights[q]-heights[p], 2L*(q-p)) + 1;
                    if (start > starts[count-1]) break;
                    count--;
                }
                sites[count] = q;
                starts[count] = count == 0 ? Long.MIN_VALUE : start;
                count++;
            }
            int k = 0;
            for (int x = 0; count > 0 && x < w; x++) {
                while (k+1 < count && starts[k+1] <= x) k++;
                if (labels[offset+x] != 0) continue;
                int sx = sites[k], sy = nearestY[offset+sx];
                long dx = (long)x-sx, dy = (long)y-sy;
                if (Math.sqrt(dx*dx + dy*dy) <= radius) {
                    labels[offset+x] = labels[sy*w+sx];
                    added++;
                }
            }
        }
        return added;
    }

    // A single uncompressed grayscale strip preserves the full unsigned 32-bit label range.
    private static void write(Path target, int[] labels, int w, int h, long max) throws IOException {
        int bits = max <= 255 ? 8 : max <= 65535 ? 16 : 32;
        int fields = 10, offset = 8 + 2 + 12 * fields + 4;
        long bytes = (long)labels.length * (bits / 8);
        if (bytes + offset > 0xffffffffL) throw new IOException("Output exceeds classic TIFF size. Supply separate registered fields");
        try (var out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(target)))) {
            out.writeShort(0x4d4d); out.writeShort(42); out.writeInt(8); out.writeShort(fields);
            field(out, 256, 4, w); field(out, 257, 4, h); field(out, 258, 3, bits);
            field(out, 259, 3, 1); field(out, 262, 3, 1); field(out, 273, 4, offset);
            field(out, 277, 3, 1); field(out, 278, 4, h); field(out, 279, 4, bytes); field(out, 339, 3, 1);
            out.writeInt(0);
            for (int id : labels) {
                if (bits == 8) out.writeByte(id);
                else if (bits == 16) out.writeShort(id);
                else out.writeInt(id);
            }
        }
    }

    private static void field(DataOutputStream out, int tag, int type, long value) throws IOException {
        out.writeShort(tag); out.writeShort(type); out.writeInt(1);
        if (type == 3) { out.writeShort((int)value); out.writeShort(0); }
        else out.writeInt((int)value);
    }
}
