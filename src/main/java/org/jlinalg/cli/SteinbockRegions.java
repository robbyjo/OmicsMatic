/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** The five default 2-D measurements in steinbock 0.16.3 measure regionprops. */
final class SteinbockRegions {
    static final String HEADER =
            "Object,area,centroid-0,centroid-1,axis_major_length,axis_minor_length,eccentricity";

    record Region(long object, long area, double centroid0, double centroid1,
                  double majorAxisLength, double minorAxisLength, double eccentricity) {}

    private SteinbockRegions() {}

    /** The mask is row-major, with zero background and unsigned 32-bit label patterns. */
    static List<Region> measure(int width, int height, int[] mask) {
        if (width <= 0 || height <= 0 || mask == null || (long) width * height != mask.length) {
            throw new IllegalArgumentException("Mask dimensions must be positive and match its pixel count");
        }
        Map<Integer, Moments> objects = new HashMap<>();
        for (int y = 0, index = 0; y < height; y++) {
            for (int x = 0; x < width; x++, index++) {
                int id = mask[index];
                if (id != 0) {
                    objects.computeIfAbsent(id, ignored -> new Moments()).locate(x, y);
                }
            }
        }
        objects.values().forEach(Moments::center);
        for (int y = 0, index = 0; y < height; y++) {
            for (int x = 0; x < width; x++, index++) {
                int id = mask[index];
                if (id != 0) {
                    objects.get(id).include(x, y);
                }
            }
        }
        List<Region> result = new ArrayList<>(objects.size());
        objects.entrySet().stream().sorted(Map.Entry.comparingByKey(Integer::compareUnsigned))
                .forEach(e -> result.add(e.getValue().region(Integer.toUnsignedLong(e.getKey()))));
        return result;
    }

    static void write(Path file, List<Region> regions) throws IOException {
        try (BufferedWriter out = Files.newBufferedWriter(file, StandardCharsets.UTF_8)) {
            out.write(HEADER);
            out.newLine();
            for (Region r : regions) {
                out.write(r.object() + "," + (double) r.area() + "," + r.centroid0() + ","
                        + r.centroid1() + "," + r.majorAxisLength() + "," + r.minorAxisLength()
                        + "," + r.eccentricity());
                out.newLine();
            }
        }
    }

    private static final class Moments {
        private long n, sumX, sumY;
        private int minX = Integer.MAX_VALUE, minY = Integer.MAX_VALUE;
        private double localX, localY, xx, yy, xy;

        void locate(int x, int y) {
            n++;
            sumX += x;
            sumY += y;
            minX = Math.min(minX, x);
            minY = Math.min(minY, y);
        }

        // Center in the object's bounding box, as in regionprops.
        void center() {
            localX = (sumX - n * minX) / (double) n;
            localY = (sumY - n * minY) / (double) n;
        }

        void include(int x, int y) {
            double dx = (x - minX) - localX;
            double dy = (y - minY) - localY;
            xx += dx * dx;
            yy += dy * dy;
            xy += dx * dy;
        }

        Region region(long id) {
            double vx = xx / n, vy = yy / n, cov = xy / n;
            double large = (vx + vy + Math.hypot(vx - vy, 2 * cov)) / 2;
            // Use the determinant for the small eigenvalue of thin or nearly collinear objects.
            double small = large == 0 ? 0 : Math.max(0, (Math.max(vx, vy) / large)
                    * Math.min(vx, vy) - (cov / large) * cov);
            double eccentricity = large == 0 ? 0 : Math.sqrt(Math.max(0, 1 - small / large));
            return new Region(id, n, sumY / (double) n, sumX / (double) n, 4 * Math.sqrt(large),
                    4 * Math.sqrt(small), eccentricity);
        }
    }
}
