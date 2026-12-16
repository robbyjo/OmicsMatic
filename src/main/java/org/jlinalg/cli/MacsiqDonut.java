/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Whole-cell marker measurements on externally supplied, registered instance labels. */
final class MacsiqDonut {
    static final Set<String> OPTIONS = Set.of("labels", "label-plane", "channels", "out");
    static final String HELP = """
            macsiqview measure --labels LABELS.tif --channels CHANNELS.tsv --out NEW [--label-plane 1]
              Measure mean raw fluorescence within each supplied positive cell label (zero is background).
              CHANNELS.tsv has tab-separated columns channel, image and optional one-based plane.
              Image paths are resolved beside CHANNELS.tsv. All selected grayscale TIFF planes must share
              the label dimensions and registration. cell-expression.tsv reports area, zero-based pixel
              centroid and mean signal. Provide final cell masks for whole-cell expression measurements.
            """;

    private record Channel(String name, Path file, int plane) {}
    private static final class Cell {
        final long id;
        final int index;
        long area;
        long xSum;
        long ySum;

        Cell(long id, int index) {
            this.id = id;
            this.index = index;
        }
    }

    private record Mask(int width, int height, int[] indexedPixels, List<Cell> cells) {}

    private MacsiqDonut() {}

    static void run(String operation, Map<String, String> options, Path dir,
                    Map<String, Object> manifest, List<String> warnings) throws IOException {
        if (!"measure".equals(operation)) throw new IOException("Expected macsiqview measure");
        Path labels = Path.of(FollowupSupport.required(options, "labels"));
        Path table = Path.of(FollowupSupport.required(options, "channels")).toAbsolutePath().normalize();
        int plane = FollowupSupport.integer(options, "label-plane", 1, 1, Integer.MAX_VALUE);
        List<Channel> channels = channels(table);
        Mask mask = index(readPlane(labels, plane));
        List<Map<String, Object>> sources = new ArrayList<>();
        try (BufferedWriter writer = Files.newBufferedWriter(dir.resolve("cell-expression.tsv"))) {
            writer.write("label\tarea_pixels\tcentroid_x_px\tcentroid_y_px\tchannel\tmean_intensity\n");
            for (Channel channel : channels) {
                var signal = readPlane(channel.file(), channel.plane());
                writeChannel(writer, mask, channel.name(), signal);
                sources.add(Map.of("channel", channel.name(), "image", channel.file().toString(),
                        "plane", channel.plane(), "sha256", FollowupSupport.hash(channel.file())));
            }
        }
        manifest.put("label_sha256", FollowupSupport.hash(labels));
        manifest.put("label_plane", plane);
        manifest.put("channels_tsv_sha256", FollowupSupport.hash(table));
        manifest.put("channel_sources", sources);
        manifest.put("width_pixels", mask.width());
        manifest.put("height_pixels", mask.height());
        manifest.put("cells", mask.cells().size());
        manifest.put("rows", (long) mask.cells().size() * channels.size());
        if (mask.cells().isEmpty()) warnings.add("The selected label plane is all background. Check the label-plane number.");
    }

    private static CellProfilerTiff readPlane(Path path, int plane) throws IOException {
        if (Files.notExists(path)) throw new java.nio.file.NoSuchFileException(path.toString());
        return CellProfilerTiff.read(path, plane);
    }

    private static List<Channel> channels(Path path) throws IOException {
        List<Channel> rows = new ArrayList<>();
        Set<String> names = new HashSet<>();
        try (var in = Files.newBufferedReader(path)) {
            String header = in.readLine();
            boolean withPlane = "channel\timage\tplane".equals(header);
            if (!withPlane && !"channel\timage".equals(header))
                throw new IOException("Use TSV columns channel, image and optional plane, in that order");
            int line = 1;
            for (String record; (record = in.readLine()) != null;) {
                line++;
                String[] fields = record.split("\t", -1);
                if (fields.length != (withPlane ? 3 : 2) || fields[0].isBlank() || fields[1].isBlank())
                    throw new IOException("Incomplete channel table row " + line);
                String name = fields[0].strip();
                if (!names.add(name)) throw new IOException("Duplicate channel name at row " + line + ": " + name);
                int plane = 1;
                if (withPlane) {
                    try {
                        plane = Integer.parseInt(fields[2].strip());
                    } catch (NumberFormatException ex) {
                        throw new IOException("Expected a one-based TIFF plane at channel row " + line, ex);
                    }
                    if (plane < 1) throw new IOException("TIFF planes start at 1 (channel row " + line + ")");
                }
                rows.add(new Channel(name, path.getParent().resolve(fields[1].strip()).normalize(), plane));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply at least one intensity channel");
        return rows;
    }

    private static Mask index(CellProfilerTiff labels) throws IOException {
        int w = labels.width(), h = labels.height();
        int[] indexed = new int[Math.multiplyExact(w, h)];
        Map<Long, Cell> cells = new HashMap<>();
        double[] row = new double[w];
        for (int y = 0; y < h; y++) {
            labels.sampleRow(y, row);
            for (int x = 0; x < w; x++) {
                long id = CellposeMaskComparison.label(row[x], x, y);
                if (id == 0) continue;
                Cell cell = cells.get(id);
                if (cell == null) {
                    cell = new Cell(id, cells.size() + 1);
                    cells.put(id, cell);
                }
                indexed[y*w+x] = cell.index;
                cell.area++;
                cell.xSum += x;
                cell.ySum += y;
            }
        }
        var sorted = new ArrayList<>(cells.values());
        sorted.sort(Comparator.comparingLong(cell -> cell.id));
        return new Mask(w, h, indexed, sorted);
    }

    private static void writeChannel(BufferedWriter out, Mask mask, String channel,
                                     CellProfilerTiff signal) throws IOException {
        if (signal.width() != mask.width() || signal.height() != mask.height())
            throw new IOException("Image for channel " + channel + " must match the label width and height");
        double[] sum = new double[mask.cells().size() + 1];
        double[] correction = new double[sum.length];
        double[] row = new double[mask.width()];
        for (int y = 0; y < mask.height(); y++) {
            signal.sampleRow(y, row);
            for (int x = 0; x < row.length; x++) {
                int cell = mask.indexedPixels()[y*row.length+x];
                if (cell == 0) continue;
                double value = row[x];
                if (!Double.isFinite(value))
                    throw new IOException("Nonfinite intensity inside a cell at x=" + x + ", y=" + y + " in " + channel);
                double updated = sum[cell] + value;
                if (!Double.isFinite(updated)) throw new IOException("Intensity sum overflowed in channel " + channel);
                // Neumaier compensation retains small values alongside large, signed float intensities.
                correction[cell] += Math.abs(sum[cell]) >= Math.abs(value)
                        ? (sum[cell] - updated) + value : (value - updated) + sum[cell];
                sum[cell] = updated;
            }
        }
        for (Cell cell : mask.cells()) {
            double mean = (sum[cell.index] + correction[cell.index]) / cell.area;
            if (!Double.isFinite(mean)) throw new IOException("Nonfinite mean in channel " + channel + " for label " + cell.id);
            out.write(cell.id + "\t" + cell.area + "\t" + (double)cell.xSum / cell.area + "\t"
                    + (double)cell.ySum / cell.area + "\t" + channel + "\t" + mean + "\n");
        }
    }
}
