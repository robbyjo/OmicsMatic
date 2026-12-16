/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.Raster;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;

/** One channel and time point. The tile origin is in voxel units. */
record MacsiqTile(String id, Path path, int width, int height, int depth, int bits,
                  double x, double y, double z, List<Path> slices) {
    static List<MacsiqTile> readLayout(Path manifest) throws IOException {
        var tiles = new ArrayList<MacsiqTile>();
        var ids = new HashSet<String>();
        try (var table = new GwasE2gTsv(manifest, "tile", "path", "x", "y", "z")) {
            while (table.next()) {
                String id = table.get("tile");
                if (id.isBlank() || !ids.add(id)) throw new IOException("Empty or duplicate tile ID at row " + table.line());
                Path path = manifest.toAbsolutePath().getParent().resolve(table.get("path")).normalize();
                List<Path> slices = List.of();
                if (path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".txt")) {
                    try (var lines = Files.lines(path)) {
                        slices = lines.filter(s -> !s.isBlank()).map(s -> path.getParent().resolve(s.strip()).normalize()).toList();
                    }
                    if (slices.isEmpty()) throw new IOException("Empty TIFF slice list " + path);
                }
                int[] info = info(slices.isEmpty() ? path : slices.get(0));
                if (!slices.isEmpty() && info[2] != 1) throw new IOException("Supply one 2D TIFF per line of " + path);
                int depth = slices.isEmpty() ? info[2] : slices.size();
                var tile = new MacsiqTile(id, path, info[0], info[1], depth, info[3], coordinate(table.get("x")),
                        coordinate(table.get("y")), coordinate(table.get("z")), slices);
                if (!tiles.isEmpty() && tile.bits != tiles.get(0).bits) throw new IOException("All tiles must have the same bit depth");
                tiles.add(tile);
            }
        }
        if (tiles.isEmpty()) throw new IOException("Tile table is empty");
        return tiles;
    }

    private static double coordinate(String text) throws IOException {
        double v = Double.parseDouble(text);
        if (!Double.isFinite(v) || Math.abs(v) > (1L << 40)) throw new IOException("Invalid tile coordinate " + text);
        return v;
    }

    private static int[] info(Path file) throws IOException {
        if (!Files.isRegularFile(file)) throw new java.nio.file.NoSuchFileException(file.toString());
        try (var in = ImageIO.createImageInputStream(file.toFile())) {
            if (in == null) throw new IOException("Cannot open " + file);
            var readers = ImageIO.getImageReaders(in);
            if (!readers.hasNext()) throw new IOException("Use grayscale TIFF stacks or an ordered list of TIFF slices: " + file);
            var r = readers.next();
            try {
                r.setInput(in, false, false);
                if (!r.getFormatName().toLowerCase(Locale.ROOT).startsWith("tif")) throw new IOException("Expected TIFF: " + file);
                int depth = r.getNumImages(true);
                var tags = TIFFDirectory.createFromMetadata(r.getImageMetadata(0));
                int bits = tags.containsTIFFField(258) ? tags.getTIFFField(258).getAsInt(0) : 1;
                if ((bits != 8 && bits != 16) || (tags.containsTIFFField(339) && tags.getTIFFField(339).getAsInt(0) != 1)
                        || !tags.containsTIFFField(262) || tags.getTIFFField(262).getAsInt(0) != 1
                        || (tags.containsTIFFField(277) && tags.getTIFFField(277).getAsInt(0) != 1))
                    throw new IOException("Supply unsigned 8- or 16-bit BlackIsZero grayscale TIFF planes: " + file);
                if (tags.containsTIFFField(270)) {
                    String desc = tags.getTIFFField(270).getAsString(0);
                    var dims = java.util.regex.Pattern.compile("(?m)(?:Size[CT]\\s*=\\s*[\"']|^(?:channels|frames)=)(\\d+)").matcher(desc);
                    while (dims.find()) if (Long.parseLong(dims.group(1)) > 1)
                        throw new IOException("Separate channels and time points before stitching " + file);
                    var imagej = java.util.regex.Pattern.compile("(?m)^images=(\\d+)").matcher(desc);
                    if (imagej.find() && Long.parseLong(imagej.group(1)) != depth)
                        throw new IOException("Export one TIFF directory per Z plane or list separate slices: " + file);
                }
                return new int[]{r.getWidth(0), r.getHeight(0), depth, bits};
            } finally { r.dispose(); }
        }
    }

    static final class Cache {
        private record Key(int tile, int z) {}
        private final LinkedHashMap<Key, Raster> cache = new LinkedHashMap<>(16, 0.75f, true);
        private final long limit = Math.min(256L << 20, Runtime.getRuntime().maxMemory() / 6);
        private long bytes;

        Raster plane(List<MacsiqTile> tiles, int index, int z) throws IOException {
            var key = new Key(index, z);
            Raster found = cache.get(key);
            if (found != null) return found;
            var t = tiles.get(index);
            Path file = t.slices.isEmpty() ? t.path : t.slices.get(z);
            if (!Files.isRegularFile(file)) throw new java.nio.file.NoSuchFileException(file.toString());
            if (!t.slices.isEmpty() && z > 0 && info(file)[2] != 1) throw new IOException("Expected one plane in " + file);
            var image = CellProfilerTiff.read(file, t.slices.isEmpty() ? z + 1 : 1);
            if (image.width() != t.width || image.height() != t.height || image.bits() != t.bits || image.format() != 1)
                throw new IOException("Inconsistent plane in tile " + t.id + " at Z=" + z);
            long add = (long) t.width * t.height * (t.bits / 8);
            var iter = cache.entrySet().iterator();
            while (iter.hasNext() && bytes + add > limit) {
                var old = tiles.get(iter.next().getKey().tile());
                bytes -= (long) old.width * old.height * (old.bits / 8);
                iter.remove();
            }
            cache.put(key, image.raster());
            bytes += add;
            return image.raster();
        }
    }
}
