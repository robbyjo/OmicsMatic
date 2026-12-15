/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVPrinter;

final class SteinbockNative {
    private SteinbockNative() {}

    static void run(String operation, Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        boolean measure = operation.equals("measure");
        boolean intensities = measure || operation.equals("intensities");
        boolean regions = measure || operation.equals("regionprops");
        boolean filter = operation.equals("hot-pixels");
        var pairs = SteinbockInputs.pairs(options, intensities || filter, intensities || regions);
        List<String> names = List.of();
        if (intensities) {
            Path panel = GgdistData.file(options, "panel", manifest);
            names = SteinbockInputs.panel(panel);
        }
        String maskType = options.getOrDefault("mask-dtype", System.getenv().getOrDefault("STEINBOCK_MASK_DTYPE", "uint16"));
        if (!filter && !List.of("uint16","uint32").contains(maskType))
            throw new IOException("For the native label reader, use --mask-dtype uint16 or uint32");
        String imageType = options.getOrDefault("image-dtype", System.getenv().getOrDefault("STEINBOCK_IMG_DTYPE","float32"));
        if (intensities && !List.of("float32","float64").contains(imageType))
            throw new IOException("Use --image-dtype float32 or float64 for native intensity measurements");
        var aggregate = SteinbockIntensities.Aggregate.parse(options.getOrDefault("aggregate", "mean"));
        double threshold = FollowupSupport.number(options, "threshold", 50);
        if (filter && !Double.isFinite(threshold)) throw new IOException("The hot-pixel threshold must be finite");

        if (intensities) Files.createDirectory(dir.resolve("intensities"));
        if (regions) Files.createDirectory(dir.resolve("regionprops"));
        if (filter) Files.createDirectory(dir.resolve("img"));
        var files = new ArrayList<Map<String,Object>>();
        long objectCount = 0;
        for (var pair : pairs) {
            var record = new LinkedHashMap<String,Object>();
            record.put("acquisition", pair.name());
            if (pair.image() != null) record.put("image_sha256", FollowupSupport.hash(pair.image()));
            if (pair.mask() != null) record.put("mask_sha256", FollowupSupport.hash(pair.mask()));
            var image = pair.image() == null ? null : SteinbockImage.open(pair.image());
            if (filter) {
                record.put("hot_pixels_replaced", SteinbockHotPixels.write(image,
                        dir.resolve("img").resolve(pair.name() + ".tiff"), threshold));
            } else {
                var mask = SteinbockImage.open(pair.mask());
                if (image != null && (mask.width() != image.width() || mask.height() != image.height()))
                    throw new IOException("Image and mask dimensions differ for " + pair.name());
                int[] labels = mask.labels(maskType.equals("uint32"), warnings);
                long objects;
                if (regions) {
                    var properties = SteinbockRegions.measure(mask.width(), mask.height(), labels);
                    SteinbockRegions.write(dir.resolve("regionprops").resolve(pair.name() + ".csv"), properties);
                    objects = properties.size();
                } else objects = 0;
                if (intensities) {
                    if (image.channels() != names.size()) throw new IOException(pair.name() + " has " + image.channels()
                            + " image channels and the panel keeps " + names.size() + ". Supply the matching panel in image order");
                    long measured = writeIntensities(dir.resolve("intensities").resolve(pair.name() + ".csv"), image,
                            labels, names, aggregate, imageType.equals("float32"));
                    if (regions && objects != measured) throw new IOException("Region and intensity label counts differ");
                    objects = measured;
                }
                objectCount += objects;
                record.put("objects", objects);
                if (objects == 0) warnings.add("No positive object labels in " + pair.mask().getFileName() + ". The output contains the column headers.");
            }
            if (image != null) {
                record.put("channels", image.channels());
                record.put("width", image.width());
                record.put("height", image.height());
            }
            if (pair.image() != null && !record.get("image_sha256").equals(FollowupSupport.hash(pair.image())))
                throw new IOException("Image changed during measurement: " + pair.image());
            if (pair.mask() != null && !record.get("mask_sha256").equals(FollowupSupport.hash(pair.mask())))
                throw new IOException("Mask changed during measurement: " + pair.mask());
            files.add(record);
        }
        manifest.put("acquisitions", files);
        if (filter) manifest.put("hot_pixel_threshold", threshold);
        else { manifest.put("objects", objectCount); manifest.put("mask_dtype", maskType); }
        if (intensities) {
            manifest.put("aggregation", aggregate.name());
            manifest.put("image_dtype", imageType);
            manifest.put("channels", names);
            if (!manifest.get("panel_sha256").equals(FollowupSupport.hash(Path.of(options.get("panel")))))
                throw new IOException("Panel changed during measurement");
        }
    }

    private static int writeIntensities(Path file, SteinbockImage image, int[] labels, List<String> names,
                                        SteinbockIntensities.Aggregate aggregate, boolean singlePrecision) throws IOException {
        var objects = new SteinbockIntensities(labels);
        long[] ids = objects.objects();
        double[][] values = new double[names.size()][];
        for (int c = 0; c < values.length; c++)
            values[c] = objects.measure(image.values(c,singlePrecision), aggregate, singlePrecision);
        try (var output = Files.newBufferedWriter(file); var csv = new CSVPrinter(output, CSVFormat.RFC4180)) {
            csv.print("Object");
            csv.printRecord(names);
            for (int i = 0; i < ids.length; i++) {
                csv.print(ids[i]);
                for (double[] column : values) {
                    double v = column[i];
                    if (Double.isNaN(v)) csv.print("");
                    else if (Double.isInfinite(v)) csv.print(v > 0 ? "inf" : "-inf");
                    else csv.print(v);
                }
                csv.println();
            }
        }
        return ids.length;
    }
}
