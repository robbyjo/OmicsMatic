/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Apply the full-plane split unchanged when summarizing a segmented object. */
final class ImcPixelStats {
    private ImcPixelStats() {}

    private static final class Sum {
        int n;
        double sum, correction;

        void add(double v) {
            n++;
            double next = sum + v;
            correction += sum >= v ? (sum - next) + v : (v - next) + sum;
            sum = next;
        }

        double mean() { return (sum + correction) / n; }
    }

    private static final class Group {
        int pixels;
        final Sum signal = new Sum(), noise = new Sum();

        void add(double v, double threshold) {
            pixels++;
            if (v > threshold) signal.add(v);
            else if (v <= threshold) noise.add(v);
        }

        double write(TableWriter table, String id, String marker, int label, double threshold,
                     Map<String,Long> counts) throws IOException {
            double s = signal.mean(), b = noise.mean(), ratio = s / b;
            String status;
            if (Double.isNaN(threshold)) status = "CONSTANT";
            else if (signal.n == 0) status = "NO_SIGNAL";
            else if (noise.n == 0) status = "NO_NOISE";
            else if (b == 0) status = "ZERO_NOISE";
            else if (!Double.isFinite(ratio)) throw new IOException("Rescale intensities for " + id + " / " + marker);
            else status = "OK";
            counts.merge(status, 1L, Long::sum);
            if (label == 0)
                table.printRecord(id, marker, threshold, pixels, signal.n, noise.n, s, b, number(ratio), status);
            else
                table.printRecord(id, marker, label, threshold, pixels, signal.n, noise.n, s, b, number(ratio), status);
            return ratio;
        }
    }

    static final class Marker {
        private int images;
        private boolean undefined;
        private final Sum finite = new Sum(), signal = new Sum();

        void add(double ratio, double meanSignal) {
            images++;
            if (Double.isNaN(ratio)) undefined = true;
            if (Double.isFinite(ratio)) finite.add(ratio);
            signal.add(meanSignal);
        }

        void write(String name, TableWriter t) throws IOException {
            double mean = undefined ? Double.NaN : images == finite.n ? finite.mean() : Double.POSITIVE_INFINITY;
            t.printRecord(name, images, finite.n, number(mean), number(log2(mean)), finite.mean(),
                    signal.mean(), log2(signal.mean()));
        }

        private static double log2(double v) { return Math.log(v) / Math.log(2.0); }
    }

    private static String number(double value) {
        return value == Double.POSITIVE_INFINITY ? "Inf" : Double.toString(value);
    }

    /** Compact indices avoid allocating an array up to the highest external mask ID. */
    static final class Mask {
        final int[] index, labels;

        Mask(int[] raw) {
            var ids = new TreeMap<Integer,Integer>();
            for (int v : raw) if (v != 0) ids.put(v, 0);
            labels = new int[ids.size()];
            int i = 0;
            for (var item : ids.entrySet()) {
                labels[i] = item.getKey();
                item.setValue(i++);
            }
            index = new int[raw.length];
            for (i = 0; i < raw.length; i++) index[i] = raw[i] == 0 ? -1 : ids.get(raw[i]);
        }
    }

    static void measure(String id, String marker, double[] raw, Mask mask, Marker summary,
                        TableWriter planes, TableWriter cells, Map<String,Long> planeCounts,
                        Map<String,Long> cellCounts) throws IOException {
        double threshold = ImcOtsu.threshold(raw);
        Group all = new Group();
        Group[] objects = new Group[mask == null ? 0 : mask.labels.length];
        Arrays.setAll(objects, i -> new Group());
        for (int i = 0; i < raw.length; i++) {
            all.add(raw[i], threshold);
            if (mask != null && mask.index[i] >= 0) objects[mask.index[i]].add(raw[i], threshold);
        }
        double ratio = all.write(planes, id, marker, 0, threshold, planeCounts);
        summary.add(ratio, all.signal.mean());
        for (int i = 0; i < objects.length; i++)
            objects[i].write(cells, id, marker, mask.labels[i], threshold, cellCounts);
    }
}
