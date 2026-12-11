/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.TreeMap;

/** Measurements on aligned 2D pixel grids, in the acquisition's intensity units. */
final class HarmonyImagingRegions {
    private HarmonyImagingRegions() {}

    static int[] threshold(double[] image, int width, int height, double level) {
        int[] labels = new int[image.length];
        for (int i = 0; i < image.length; i++) {
            if (!Double.isFinite(image[i])) throw new IllegalArgumentException("Nonfinite segmentation signal at pixel " + i);
            if (image[i] > level) labels[i] = -1;
        }
        int[] queue = new int[image.length];
        int label = 0;
        for (int start = 0; start < labels.length; start++) {
            if (labels[start] != -1) continue;
            labels[start] = ++label;
            queue[0] = start;
            int end = 1;
            for (int head = 0; head < end; head++) {
                int point = queue[head], x = point % width, y = point / width;
                for (int yy = Math.max(0, y - 1); yy <= Math.min(height - 1, y + 1); yy++) {
                    for (int xx = Math.max(0, x - 1); xx <= Math.min(width - 1, x + 1); xx++) {
                        int neighbor = yy * width + xx;
                        if (labels[neighbor] == -1) {
                            labels[neighbor] = label;
                            queue[end++] = neighbor;
                        }
                    }
                }
            }
        }
        return labels;
    }

    private static final class Region {
        int pixels, next, spots;
        boolean border;
        long xSum, ySum;
        double sum;
        double[] values;
    }

    private static final class Spot {
        int owner, pixels;
        Spot(int first) { owner = first; }
    }

    record Summary(int retainedObjects, int unassignedSpots) {}

    static Summary measure(Path result, int width, int height, int[] labels, double[] signal, int[] spots,
                        int minPixels, int minSpotPixels, boolean excludeBorder, double background) throws IOException {
        Map<Integer, Region> regions = new TreeMap<>();
        Map<Integer, Spot> spotMap = new HashMap<>();
        for (int i = 0; i < labels.length; i++) {
            double corrected = signal[i] - background;
            if (!Double.isFinite(corrected)) throw new IOException("Nonfinite background-corrected signal at pixel " + i);
            signal[i] = corrected;
            int object = labels[i], x = i % width, y = i / width;
            if (object > 0) {
                Region r = regions.computeIfAbsent(object, ignored -> new Region());
                r.pixels++;
                r.xSum += x;
                r.ySum += y;
                r.sum += corrected;
                r.border |= x == 0 || x == width - 1 || y == 0 || y == height - 1;
            }
            if (spots != null && spots[i] > 0) {
                Spot s = spotMap.computeIfAbsent(spots[i], ignored -> new Spot(object));
                s.pixels++;
                if (s.owner != object) s.owner = -1;
            }
        }
        int smallRegions = 0, borderRegions = 0;
        for (Region r : regions.values()) {
            if (r.pixels < minPixels) smallRegions++;
            else if (excludeBorder && r.border) borderRegions++;
            else r.values = new double[r.pixels];
        }
        int smallSpots = 0, unassigned = 0, assigned = 0;
        for (Spot s : spotMap.values()) {
            Region owner = regions.get(s.owner);
            if (s.pixels < minSpotPixels) smallSpots++;
            else if (owner == null || owner.values == null) unassigned++;
            else { owner.spots++; assigned++; }
        }
        for (int i = 0; i < labels.length; i++) {
            if (labels[i] == 0) continue;
            Region r = regions.get(labels[i]);
            if (r.values == null) labels[i] = 0;
            else r.values[r.next++] = signal[i];
        }
        Files.createDirectory(result);
        int kept = 0, positive = 0;
        long totalPixels = 0;
        double totalSignal = 0, sumMeans = 0;
        try (BufferedWriter objects = Files.newBufferedWriter(result.resolve("objects.tsv"))) {
            objects.write("object_id\tpixels\tcentroid_x\tcentroid_y\tintensity_sum\tintensity_mean\tintensity_median\tspots\tpuncta_positive\n");
            for (var entry : regions.entrySet()) {
                Region r = entry.getValue();
                if (r.values == null) continue;
                Arrays.sort(r.values);
                int middle = r.pixels / 2;
                double median = r.values[middle];
                if (r.pixels % 2 == 0) median = .5 * r.values[middle - 1] + .5 * median;
                double mean = r.sum / r.pixels;
                if (!Double.isFinite(r.sum)) throw new IOException("Intensity sum overflow for region " + entry.getKey());
                objects.write(entry.getKey() + "\t" + r.pixels + "\t" + (double) r.xSum / r.pixels + "\t"
                        + (double) r.ySum / r.pixels + "\t" + r.sum + "\t" + mean + "\t" + median + "\t"
                        + (spots == null ? "NA\tNA" : r.spots + "\t" + (r.spots > 0 ? "1" : "0")) + "\n");
                kept++;
                if (r.spots > 0) positive++;
                totalPixels += r.pixels;
                totalSignal += r.sum;
                sumMeans += mean;
            }
        }
        if (!Double.isFinite(totalSignal) || !Double.isFinite(sumMeans)) throw new IOException("Field intensity sum overflow");
        writeRuns(result.resolve("regions.tsv"), width, height, labels);
        Files.writeString(result.resolve("field.tsv"),
                "width\theight\tinput_objects\tbelow_min_area\tborder_excluded\tretained_objects\tretained_pixels"
                + "\tpooled_pixel_mean\tmean_of_object_means\tinput_spots\tbelow_min_spot_area\tunassigned_spots"
                + "\tassigned_spots\tpositive_objects\tpositive_fraction\n"
                + width + "\t" + height + "\t" + regions.size() + "\t" + smallRegions + "\t" + borderRegions
                + "\t" + kept + "\t" + totalPixels + "\t" + (kept == 0 ? "NA" : Double.toString(totalSignal / totalPixels))
                + "\t" + (kept == 0 ? "NA" : Double.toString(sumMeans / kept)) + "\t"
                + (spots == null ? "NA\tNA\tNA\tNA\tNA\tNA"
                        : spotMap.size() + "\t" + smallSpots + "\t" + unassigned + "\t" + assigned + "\t" + positive
                          + "\t" + (kept == 0 ? "NA" : Double.toString((double) positive / kept))) + "\n");
        return new Summary(kept, unassigned);
    }

    /** Zero-based pixel rows and half-open horizontal runs, covering each retained pixel exactly once. */
    private static void writeRuns(Path file, int width, int height, int[] labels) throws IOException {
        try (BufferedWriter out = Files.newBufferedWriter(file)) {
            out.write("y\tx_start\tx_end_exclusive\tobject_id\n");
            for (int y = 0; y < height; y++) {
                int x = 0, base = y * width;
                while (x < width) {
                    int start = x, label = labels[base + x++];
                    while (x < width && labels[base + x] == label) x++;
                    if (label != 0) out.write(y + "\t" + start + "\t" + x + "\t" + label + "\n");
                }
            }
        }
    }
}
