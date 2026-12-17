/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.awt.image.DataBuffer;
import java.awt.image.IndexColorModel;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import javax.imageio.ImageIO;
import javax.imageio.stream.FileImageInputStream;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Offline, linear, full-opacity color review of prepared quantitative image planes. */
final class OmeroReviewCli {
    private OmeroReviewCli() {}

    static final String HELP = """
            omero-review render --input planes.tsv --channels '1|0:4095$00FFFF,2|20:600$FF0080' --out NEW
              [--z 0] [--t 0] [--region x,y,width,height]
              Supply channel (one-based), z, t (zero-based) and path columns for local single-plane
              unsigned grayscale PNG or TIFF images. Paths are relative to the table. Quote --channels
              literally. Each entry gives channel|start:end$RRGGBB. Negate an ID to disable it.
              Review additive composite.png, individual PNGs and raw intensity statistics in channels.tsv.
              No server access. Linear integer windows only. Missing files or planes skip with code 3.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("render")) throw new IllegalArgumentException("Use omero-review render");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "channels", "out", "z", "t", "region"));
            return VariantScoreAnalysis.execute("omero-review", "render", opts, out, err,
                    (dir, manifest, warnings) -> render(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See omero-review --help.");
            return 2;
        }
    }

    private record Key(int channel, int z, int t) {}
    private record Channel(int id, int low, int high, String color) {}
    private record Plane(int width, int height, int bits, Rectangle area, BufferedImage image) {}
    private static final Pattern CHANNEL = Pattern.compile("(-?)([1-9][0-9]*)\\|([0-9]+):([0-9]+)\\$([0-9A-Fa-f]{6})");

    private static int natural(String value, String field) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Use a nonnegative integer for " + field);
    }

    private static List<Channel> active(String spec) throws IOException {
        var channels = new ArrayList<Channel>();
        var seen = new HashSet<Integer>();
        for (String entry : spec.split(",", -1)) {
            var match = CHANNEL.matcher(entry);
            if (!match.matches()) throw new IOException("Use literal channel|start:end$RRGGBB entries in --channels");
            int id = natural(match.group(2), "channel");
            if (!seen.add(id)) throw new IOException("Specify each channel only once. Duplicate channel " + id);
            int low = natural(match.group(3), "start");
            int high = natural(match.group(4), "end");
            if (low >= high || high > 65535) throw new IOException("Use 0 <= start < end <= 65535 on channel " + id);
            if (match.group(1).isEmpty()) channels.add(new Channel(id, low, high, match.group(5)));
        }
        if (channels.isEmpty()) throw new IOException("Enable at least one channel with a positive ID");
        return channels;
    }

    private static Map<Key, Path> index(Path file) throws IOException {
        var files = new HashMap<Key, Path>();
        try (var table = open(file, "channel", "z", "t", "path")) {
            for (var row : table) {
                var key = new Key(positive(field(row, "channel"), "channel"),
                        natural(field(row, "z"), "z"), natural(field(row, "t"), "t"));
                var path = file.getParent().resolve(field(row, "path")).normalize();
                if (files.put(key, path) != null) throw new IOException("Remove duplicate plane " + key);
            }
        }
        return files;
    }

    private static Rectangle region(String spec, int width, int height) throws IOException {
        if (spec == null) return new Rectangle(width, height);
        var fields = spec.split(",", -1);
        if (fields.length != 4) throw new IOException("Specify --region x,y,width,height in pixels");
        int x = natural(fields[0], "x"), y = natural(fields[1], "y");
        int w = positive(fields[2], "width"), h = positive(fields[3], "height");
        if (x > width - w || y > height - h) throw new IOException("Choose a region inside " + width + " x " + height);
        return new Rectangle(x, y, w, h);
    }

    private static Plane read(Path path, String region) throws IOException {
        try (var stream = new FileImageInputStream(path.toFile())) {
            var readers = ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Use a supported grayscale PNG or TIFF for " + path);
            var reader = readers.next();
            try {
                reader.setInput(stream);
                if (!Set.of("png", "tif", "tiff").contains(reader.getFormatName().toLowerCase(Locale.ROOT))
                        || reader.getNumImages(true) != 1) {
                    throw new IOException("Export one plane per PNG or TIFF file for " + path);
                }
                int width = reader.getWidth(0), height = reader.getHeight(0);
                Rectangle area = region(region, width, height);
                if ((long) area.width * area.height > 16_777_216L) {
                    throw new IOException("Choose --region with at most 16777216 pixels");
                }
                var params = reader.getDefaultReadParam();
                params.setSourceRegion(area);
                var image = reader.read(0, params);
                var raster = image.getRaster();
                int bits = raster.getSampleModel().getSampleSize(0);
                if (image.getColorModel() instanceof IndexColorModel || raster.getNumBands() != 1
                        || !((bits == 8 && raster.getTransferType() == DataBuffer.TYPE_BYTE)
                        || (bits == 16 && raster.getTransferType() == DataBuffer.TYPE_USHORT))) {
                    throw new IOException("Supply unsigned 8-bit or 16-bit grayscale pixels for " + path);
                }
                return new Plane(width, height, bits, area, image);
            } finally {
                reader.dispose();
            }
        }
    }

    // Preserve the renderer's separate slope and intercept operations at half-intensity ties.
    private static int[] palette(Channel channel, int bits) throws IOException {
        int[] lut = new int[1 << bits];
        if (channel.high >= lut.length) throw new IOException("Choose a window in the " + bits + "-bit input range");
        double slope = 255.0 / (channel.high - channel.low);
        int color = Integer.parseInt(channel.color, 16);
        for (int raw = channel.low + 1; raw < lut.length; raw++) {
            long q = raw >= channel.high ? 255 : Math.round(raw * slope - channel.low * slope);
            for (int shift = 0; shift <= 16; shift += 8) {
                double weight = ((color >>> shift) & 255) / 255.0;
                lut[raw] |= (int) (weight * q) << shift;
            }
        }
        return lut;
    }

    private static int merge(int pixel, int contribution) {
        int rgb = 0;
        for (int shift = 0; shift <= 16; shift += 8) {
            int component = ((pixel >>> shift) & 255) + ((contribution >>> shift) & 255);
            rgb |= Math.min(255, component) << shift;
        }
        return rgb;
    }

    private static void save(BufferedImage image, Path dest) throws IOException {
        if (!ImageIO.write(image, "PNG", dest.toFile())) throw new IOException("Install a JRE with a PNG writer");
    }

    private static void render(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws Exception {
        Pin input = input(opts, "input");
        var channels = active(FollowupSupport.required(opts, "channels"));
        var planes = index(input.path());
        int z = natural(opts.getOrDefault("z", "0"), "z");
        int t = natural(opts.getOrDefault("t", "0"), "t");
        var pins = new ArrayList<Pin>();
        BufferedImage composite = null;
        int width = 0, height = 0, bits = 0;
        try (var table = VariantScoreAnalysis.output(dir, "channels.tsv",
                "channel", "z", "t", "start", "end", "color", "bits", "x", "y", "width", "height",
                "minimum", "maximum", "mean", "at_or_below_start", "at_or_above_end", "sha256", "preview")) {
            for (Channel channel : channels) {
                var key = new Key(channel.id, z, t);
                if (!planes.containsKey(key)) throw new VariantScoreAnalysis.Unavailable(
                        "Supply the selected plane " + key + " or choose available coordinates");
                Pin pin = Pin.read(planes.get(key));
                pins.add(pin);
                Plane plane = read(pin.path(), opts.get("region"));
                Rectangle box = plane.area;
                if (composite == null) {
                    composite = new BufferedImage(box.width, box.height, BufferedImage.TYPE_INT_RGB);
                    width = plane.width;
                    height = plane.height;
                    bits = plane.bits;
                } else if (plane.width != width || plane.height != height || plane.bits != bits) {
                    throw new IOException("Match source dimensions and bit depth across active channels");
                }
                int[] palette = palette(channel, bits);
                var preview = new BufferedImage(box.width, box.height, BufferedImage.TYPE_INT_RGB);
                int min = Integer.MAX_VALUE, max = 0, low = 0, high = 0;
                long sum = 0;
                var samples = plane.image.getRaster();
                for (int y = 0; y < box.height; y++) {
                    for (int x = 0; x < box.width; x++) {
                        int value = samples.getSample(x, y, 0);
                        min = Math.min(min, value);
                        max = Math.max(max, value);
                        sum += value;
                        if (value <= channel.low) low++;
                        if (value >= channel.high) high++;
                        int rgb = palette[value];
                        preview.setRGB(x, y, rgb);
                        composite.setRGB(x, y, merge(composite.getRGB(x, y), rgb));
                    }
                }
                String file = "channel-" + channel.id + ".png";
                save(preview, dir.resolve(file));
                table.printRecord(channel.id, z, t, channel.low, channel.high, channel.color, bits,
                        box.x, box.y, box.width, box.height, min, max, sum / ((double) box.width * box.height),
                        low, high, pin.sha256(), file);
                if (max <= channel.low || min >= channel.high || Integer.parseInt(channel.color, 16) == 0) {
                    warnings.add("Channel " + channel.id + " is entirely clipped or uses black. Check its window and color.");
                }
            }
        }
        save(composite, dir.resolve("composite.png"));
        for (Pin pin : pins) pin.check();
        input.check();
        manifest.put("planes_sha256", input.sha256());
        manifest.put("channels", opts.get("channels"));
        manifest.put("rendering", "linear 0..255, opaque additive RGB");
    }
}
