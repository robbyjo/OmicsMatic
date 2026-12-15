/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;

/** Per-channel, eight-neighbor maximum with scipy.ndimage's whole-sample mirror boundary. */
final class SteinbockHotPixels {
    private SteinbockHotPixels() {}

    private static int mirror(int i, int size) {
        if (size == 1) return 0;
        if (i < 0) return 1;
        return i == size ? size - 2 : i;
    }

    static long filter(double[] input, float[] output, int width, int height, double threshold) {
        if (input.length != Math.multiplyExact(width, height) || output.length != input.length)
            throw new IllegalArgumentException("Incorrect hot-pixel plane dimensions");
        long replaced = 0;
        for (int y = 0; y < height; y++) {
            for (int x = 0; x < width; x++) {
                float value = (float)input[y*width+x];
                float maximum = (float)input[mirror(y-1,height)*width+mirror(x-1,width)];
                for (int dy = -1; dy <= 1; dy++) {
                    int offset = mirror(y + dy, height) * width;
                    for (int dx = -1; dx <= 1; dx++) {
                        if (dx == 0 && dy == 0) continue;
                        float neighbor = (float)input[offset + mirror(x + dx, width)];
                        if (neighbor > maximum) maximum = neighbor;
                    }
                }
                boolean hot = value - maximum > (float)threshold;
                output[y*width+x] = hot ? maximum : value;
                if (hot) replaced++;
            }
        }
        return replaced;
    }

    static long write(SteinbockImage image, Path file, double threshold) throws IOException {
        String axes = "ImageJ=1.54\nimages=" + image.channels() + "\nchannels=" + image.channels()
                + "\nhyperstack=true\nmode=grayscale\n\0";
        byte[] description = axes.getBytes(java.nio.charset.StandardCharsets.US_ASCII);
        var layout = ImarisImageTiff.Layout.forImage(image.width(), image.height(), image.channels(), 4, description.length);
        long replaced = 0;
        float[] plane = new float[Math.multiplyExact(image.width(), image.height())];
        var bytes = ByteBuffer.allocate(65536).order(ByteOrder.LITTLE_ENDIAN);
        try (var out = new BufferedOutputStream(Files.newOutputStream(file))) {
            ImarisImageTiff.directories(out, layout, image.width(), image.height(), image.channels(), 32, true, description);
            for (int i = 0; i < image.channels(); i++) {
                replaced += filter(image.page(i).samples(), plane, image.width(), image.height(), threshold);
                for (float value : plane) {
                    if (!bytes.hasRemaining()) { out.write(bytes.array()); bytes.clear(); }
                    bytes.putFloat(value);
                }
                out.write(bytes.array(), 0, bytes.position());
                bytes.clear();
                for (long pos = layout.planeBytes(); pos < layout.planeStride(); pos++) out.write(0);
            }
        }
        if (Files.size(file) != layout.fileBytes()) throw new IOException("Incomplete filtered TIFF " + file);
        return replaced;
    }
}
