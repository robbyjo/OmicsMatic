/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.EOFException;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;

/** Section-wise Otsu thresholding and normalized second moments of unit-square pixels. */
final class MatlabMorphology {
    private MatlabMorphology() { }

    record Result(double threshold, int foreground, int components, int area, double cx, double cy,
                  double orientation, double major, double minor, double eccentricity, int outside, int label) { }

    static final class Stack implements AutoCloseable {
        private final FileChannel channel;
        private final boolean transpose;
        private final ByteBuffer plane;
        private final float[] pixels;
        private final int[] labels;
        private final int[] queue;
        private final int nx;
        final int width, height, sections;

        Stack(Path file, boolean transpose) throws IOException {
            this.transpose = transpose;
            channel = FileChannel.open(file, StandardOpenOption.READ);
            try {
                ByteBuffer header = ByteBuffer.allocate(1024);
                readFully(header);
                if (header.getInt(208) != 0x4d415020)
                    throw new IOException("Expected an MRC2014 header with the MAP signature");
                int stamp = header.get(212) & 255;
                if (stamp == 0x44) header.order(ByteOrder.LITTLE_ENDIAN);
                else if (stamp == 0x11) header.order(ByteOrder.BIG_ENDIAN);
                else throw new IOException("Unsupported MRC machine stamp");
                nx = header.getInt(0);
                int ny = header.getInt(4);
                sections = header.getInt(8);
                if (header.getInt(12) != 2) throw new IOException("Supply a mode 2 (float32) MRC image stack");
                if (header.getInt(64) != 1 || header.getInt(68) != 2 || header.getInt(72) != 3)
                    throw new IOException("Reorder the stack to MRC MAPC=1, MAPR=2, MAPS=3 before measurement");
                int extended = header.getInt(92);
                if (nx <= 0 || ny <= 0 || sections <= 0 || extended < 0)
                    throw new IOException("Invalid MRC dimensions or extended-header size");
                long samples = (long) nx * ny;
                long offset = 1024L + extended;
                if (samples > Integer.MAX_VALUE / Float.BYTES || samples * 16 > Runtime.getRuntime().maxMemory() / 2)
                    throw new IOException("The MRC plane exceeds the available Java heap; increase -Xmx or supply smaller images");
                long planeBytes = samples * Float.BYTES;
                long available = channel.size() - offset;
                if (available < 0 || available / planeBytes != sections || available % planeBytes != 0)
                    throw new IOException("MRC dimensions and payload size disagree");
                width = transpose ? ny : nx;
                height = transpose ? nx : ny;
                plane = ByteBuffer.allocate((int) planeBytes).order(header.order());
                pixels = new float[(int) samples];
                labels = new int[(int) samples];
                queue = new int[(int) samples];
                channel.position(offset);
            } catch (IOException | RuntimeException ex) {
                channel.close();
                throw ex;
            }
        }

        private void readFully(ByteBuffer b) throws IOException {
            while (b.hasRemaining())
                if (channel.read(b) < 0) throw new EOFException("Truncated MRC header or image plane");
            b.flip();
        }

        Result measure(int section) throws IOException {
            plane.clear();
            readFully(plane);
            int[] bins = new int[256];
            int outside = 0;
            for (int i = 0; i < pixels.length; ++i) {
                float value = plane.getFloat();
                if (!Float.isFinite(value)) throw new IOException("Nonfinite MRC intensity in section " + section);
                int index = transpose ? (i % nx) * width + i / nx : i;
                pixels[index] = value;
                if (value < 0 || value > 1) outside++;
                int bin = (int) Math.floor(Math.max(0d, Math.min(1d, value)) * 255 + 0.5);
                bins[bin]++;
            }
            double threshold = otsu(bins);
            Arrays.fill(labels, 0);
            int foreground = 0, components = 0, largest = 0, area = 0;
            // MATLAB orders connected components by their first column-major pixel.
            for (int x = 0; x < width; x++) {
                for (int y = 0; y < height; y++) {
                    int start = y * width + x;
                    if (labels[start] != 0 || pixels[start] <= threshold) continue;
                    int count = label(start, ++components, threshold);
                    foreground += count;
                    if (count > area) {
                        area = count;
                        largest = components;
                    }
                }
            }
            if (area == 0)
                return new Result(threshold, 0, 0, 0, 0, 0, 0, 0, 0, 0, outside, 0);
            double sx = 0, sy = 0;
            for (int i = 0; i < labels.length; i++) {
                if (labels[i] != largest) continue;
                sx += i % width + 1;
                sy += i / width + 1;
            }
            double cx = sx / area, cy = sy / area;
            double xx = 0, yy = 0, xy = 0;
            for (int i = 0; i < labels.length; i++) {
                if (labels[i] != largest) continue;
                double dx = (i % width + 1) - cx, dy = (i / width + 1) - cy;
                xx += dx * dx;
                yy += dy * dy;
                xy += dx * dy;
            }
            // An individual pixel is a unit square with normalized axial second moments 1/12.
            xx = xx / area + 1d / 12;
            yy = yy / area + 1d / 12;
            xy /= area;
            double gap = Math.hypot(xx - yy, 2 * xy);
            double major = 4 * Math.sqrt((xx + yy + gap) / 2);
            double minor = 4 * Math.sqrt((xx + yy - gap) / 2);
            double ratio = minor / major;
            double angle = xy == 0 ? (xx < yy ? 90 : 0) : -Math.toDegrees(Math.atan2(2 * xy, xx - yy)) / 2;
            return new Result(threshold, foreground, components, area, cx, cy, angle, major, minor,
                    Math.sqrt(Math.max(0, 1 - ratio * ratio)), outside, largest);
        }

        private int label(int start, int number, double threshold) {
            int tail = 1;
            queue[0] = start;
            labels[start] = number;
            for (int head = 0; head < tail; head++) {
                int index = queue[head], x = index % width, y = index / width;
                for (int row = Math.max(0, y - 1); row <= Math.min(height - 1, y + 1); row++) {
                    for (int col = Math.max(0, x - 1); col <= Math.min(width - 1, x + 1); col++) {
                        int next = row * width + col;
                        if (labels[next] == 0 && pixels[next] > threshold) {
                            labels[next] = number;
                            queue[tail++] = next;
                        }
                    }
                }
            }
            return tail;
        }

        void writeMask(Path path, Result measured) throws IOException {
            try (var stream = Files.newOutputStream(path, StandardOpenOption.CREATE_NEW)) {
                stream.write(("P5\n" + width + " " + height + "\n255\n").getBytes(StandardCharsets.US_ASCII));
                byte[] row = new byte[width];
                for (int y = 0; y < height; ++y) {
                    for (int x = 0; x < width; ++x)
                        row[x] = (byte) (measured.area() > 0 && labels[y * width + x] == measured.label() ? 255 : 0);
                    stream.write(row);
                }
            }
        }

        @Override public void close() throws IOException { channel.close(); }
    }

    static double otsu(int[] bins) {
        long count = 0, total = 0;
        for (int i = 0; i < bins.length; ++i) {
            count += bins[i];
            total += (long) bins[i] * i;
        }
        long left = 0, sum = 0, ties = 0, indices = 0;
        double best = -1;
        for (int i = 0; i < bins.length - 1; ++i) {
            left += bins[i];
            sum += (long) bins[i] * i;
            if (left == 0 || left == count) continue;
            double diff = (double) left * total - (double) count * sum;
            double score = diff * diff / ((double) left * (count - left));
            if (score > best) {
                best = score;
                ties = 1;
                indices = i;
            } else if (score == best) {
                ties++;
                indices += i;
            }
        }
        return ties == 0 ? 0 : (double) indices / (255 * ties);
    }
}
