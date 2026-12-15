/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.StringReader;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import java.util.Properties;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import javax.xml.parsers.DocumentBuilderFactory;
import org.xml.sax.InputSource;

/** Channel-first TIFF stack for a two-dimensional acquisition. */
record SteinbockImage(Path file, int width, int height, int channels) {
    static SteinbockImage open(Path file) throws Exception {
        try (var stream = ImageIO.createImageInputStream(file.toFile())) {
            if (stream == null) throw new IOException("Cannot open TIFF " + file);
            var readers = ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Cannot decode " + file + ". Supply a grayscale CYX TIFF or use the original reader for BigTIFF");
            var reader = readers.next();
            try {
                if (!reader.getFormatName().toLowerCase(Locale.ROOT).startsWith("tif")) throw new IOException("Expected TIFF: " + file);
                reader.setInput(stream, false, false);
                int n = reader.getNumImages(true), w = reader.getWidth(0), h = reader.getHeight(0);
                if (n < 1 || w < 1 || h < 1 || (long)w*h > Integer.MAX_VALUE)
                    throw new IOException("Each channel must contain one addressable two-dimensional plane");
                var tags = TIFFDirectory.createFromMetadata(reader.getImageMetadata(0));
                if (tags.containsTIFFField(270)) verifyAxes(tags.getTIFFField(270).getAsString(0).strip(), n, h, w);
                return new SteinbockImage(file, w, h, n);
            } finally { reader.dispose(); }
        }
    }

    private static void verifyAxes(String description, int n, int h, int w) throws Exception {
        boolean supported = true;
        if (description.startsWith("ImageJ=")) {
            var info = new Properties();
            info.load(new StringReader(description));
            supported = info.getProperty("frames", "1").equals("1") && info.getProperty("slices", "1").equals("1")
                    && Integer.parseInt(info.getProperty("channels", Integer.toString(n))) == n
                    && Integer.parseInt(info.getProperty("images", Integer.toString(n))) == n;
        } else if (description.startsWith("<") && description.contains("OME")) {
            var factory = DocumentBuilderFactory.newInstance();
            factory.setNamespaceAware(true);
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
            var doc = factory.newDocumentBuilder().parse(new InputSource(new StringReader(description)));
            var pixels = doc.getElementsByTagNameNS("*", "Pixels");
            if (pixels.getLength() == 1) {
                var e = (org.w3c.dom.Element)pixels.item(0);
                supported = e.getAttribute("SizeT").equals("1") && e.getAttribute("SizeZ").equals("1")
                        && Integer.parseInt(e.getAttribute("SizeC")) == n;
                var bindings = e.getElementsByTagNameNS("*", "TiffData");
                for (int i = 0; i < bindings.getLength(); i++) {
                    var b = (org.w3c.dom.Element)bindings.item(i);
                    String ifd = b.hasAttribute("IFD") ? b.getAttribute("IFD") : "0";
                    String channel = b.hasAttribute("FirstC") ? b.getAttribute("FirstC") : "0";
                    supported &= ifd.equals(channel);
                }
            } else supported = false;
        } else if (description.startsWith("{") && description.contains("\"shape\"")) {
            var shape = JsonParser.parseString(description).getAsJsonObject().getAsJsonArray("shape");
            int[] dims = new int[shape.size()];
            for (int i = 0; i < dims.length; i++) dims[i] = shape.get(i).getAsInt();
            supported = switch (dims.length) {
                case 2 -> n == 1 && dims[0] == h && dims[1] == w;
                case 3 -> dims[0] == n && dims[1] == h && dims[2] == w;
                case 4 -> (dims[0] == 1 && dims[1] == n && dims[2] == h && dims[3] == w)
                        || (dims[0] == n && dims[1] == h && dims[2] == w && dims[3] == 1);
                case 5, 6 -> dims[0] == 1 && dims[1] == 1 && dims[2] == n && dims[3] == h && dims[4] == w
                        && (dims.length == 5 || dims[5] == 1);
                default -> false;
            };
        }
        if (!supported) throw new IOException("Export one acquisition as channel-first grayscale pages (CYX), with singleton time and depth axes");
    }

    CellProfilerTiff page(int index) throws IOException {
        var page = CellProfilerTiff.read(file, index + 1);
        if (page.width() != width || page.height() != height) throw new IOException("Inconsistent TIFF page dimensions in " + file);
        return page;
    }

    int[] labels(boolean wide, List<String> warnings) throws IOException {
        if (channels != 1) throw new IOException("A segmentation mask must contain one label plane: " + file);
        double[] values = page(0).samples();
        int[] labels = new int[values.length];
        long max = wide ? 0xffffffffL : 65535;
        int clipped = 0, rounded = 0;
        for (int i = 0; i < values.length; i++) {
            double v = values[i];
            double integer = Math.rint(v);
            if (Double.isFinite(v) && v != integer) rounded++;
            if (!(integer >= 0 && integer <= max)) clipped++;
            labels[i] = (int)(long)Math.max(0, Math.min(max, integer));
        }
        if (clipped != 0 || rounded != 0) warnings.add(file.getFileName() + " label conversion rounded " + rounded
                + " and clipped or mapped " + clipped + " out-of-range or nonfinite values. Check mask labels"
                + (wide ? "." : " and use --mask-dtype uint32 to preserve larger IDs."));
        return labels;
    }

    double[] values(int index, boolean singlePrecision) throws IOException {
        var page = page(index);
        double[] values = page.samples();
        if (singlePrecision) {
            boolean clip = page.format() == 3 && page.bits() > 32;
            for (int i = 0; i < values.length; i++)
                values[i] = (float)(clip ? Math.max(-Float.MAX_VALUE, Math.min(Float.MAX_VALUE, values[i])) : values[i]);
        }
        return values;
    }
}
