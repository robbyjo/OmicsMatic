/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native two-dimensional fluorescence cytometry with explicit, inspectable segmentation. */
final class HarmonyImagingMeasure {
    private HarmonyImagingMeasure() {}

    private static final Set<String> KEYS = Set.of("image", "labels", "nuclear-image", "nuclear-threshold",
            "spot-labels", "spot-image", "spot-threshold", "image-plane", "region-plane", "spot-plane",
            "min-area", "min-spot-area", "exclude-border", "background", "out");
    private static final String HELP = """
            harmony-imaging measure --image SIGNAL.tif --out NEW
                (--labels REGIONS.tif | --nuclear-image DNA.tif --nuclear-threshold VALUE)
                [--spot-labels PUNCTA.tif | --spot-image SPOTS.tif --spot-threshold VALUE]
                [--min-area PIXELS] [--min-spot-area PIXELS] [--exclude-border true|false]
                [--background VALUE] [--image-plane 1] [--region-plane 1] [--spot-plane 1]

            Supply aligned, same-size single-channel grayscale TIFF planes. Zero denotes background in
            supplied masks and each positive integer identifies one object. Native thresholding groups
            8-connected pixels strictly above the specified raw intensity. Touching regions may merge.
            Areas default to one pixel. Edge objects are excluded by default. A spot is assigned when
            every pixel belongs to a single retained region. A region with at least one assigned spot
            is positive. Background subtraction is a constant offset for fluorescence statistics only.
            Inspect results/objects.tsv, results/field.tsv and the segmentation runs in results/regions.tsv.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"}) || Arrays.equals(args, new String[]{"-h"})) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, KEYS);
            FollowupSupport.required(options, "out");
            FollowupSupport.required(options, "image");
            if (options.containsKey("labels") == options.containsKey("nuclear-image"))
                throw new IllegalArgumentException("Supply exactly one of --labels or --nuclear-image.");
            if (options.containsKey("nuclear-image") != options.containsKey("nuclear-threshold"))
                throw new IllegalArgumentException("Use --nuclear-threshold with --nuclear-image.");
            if ((options.containsKey("spot-image") && options.containsKey("spot-labels"))
                    || options.containsKey("spot-image") != options.containsKey("spot-threshold"))
                throw new IllegalArgumentException("Supply --spot-labels or specify both --spot-image and --spot-threshold.");
            boolean withSpots = options.containsKey("spot-image") || options.containsKey("spot-labels");
            if (!withSpots && (options.containsKey("spot-plane") || options.containsKey("min-spot-area")))
                throw new IllegalArgumentException("Provide a spot image or spot labels for the spot options.");
            int[] status = {0};
            FollowupSupport.transaction(options, "harmony-imaging-measure", (stage, manifest) -> {
                List<String> warnings = new ArrayList<>();
                Path results = stage.resolve("results");
                try {
                    var hashes = new LinkedHashMap<String,String>();
                    CellProfilerTiff image = plane(options, "image", "image-plane", null, hashes);
                    int[] regions = regions(options, "labels", "nuclear-image", "region-plane", "nuclear-threshold", image, hashes);
                    int[] spots = withSpots
                            ? regions(options, "spot-labels", "spot-image", "spot-plane", "spot-threshold", image, hashes) : null;
                    var summary = HarmonyImagingRegions.measure(results, image.width(), image.height(), regions, image.samples(), spots,
                            FollowupSupport.integer(options, "min-area", 1, 1, Integer.MAX_VALUE),
                            FollowupSupport.integer(options, "min-spot-area", 1, 1, Integer.MAX_VALUE),
                            FollowupSupport.bool(options, "exclude-border", true), FollowupSupport.number(options, "background", 0));
                    for (var entry : hashes.entrySet()) {
                        if (!entry.getValue().equals(FollowupSupport.hash(Path.of(options.get(entry.getKey())))))
                            throw new IOException("Input changed during measurement: " + entry.getKey());
                    }
                    manifest.put("input_sha256", hashes);
                    if (summary.retainedObjects() == 0)
                        warnings.add("No region passed the area and border settings. Inspect the image, mask and field.tsv.");
                    if (summary.unassignedSpots() > 0)
                        warnings.add(summary.unassignedSpots() + " spots did not lie wholly inside one retained region. Check channel alignment and masks.");
                } catch (NoSuchFileException missing) {
                    status[0] = 3;
                    warnings.add("SKIP3. Supply a readable local TIFF at " + missing.getMessage() + " and rerun in a new output directory.");
                } catch (IOException | RuntimeException failure) {
                    status[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + " Inspect grayscale planes, dimensions, finite values and labels. Retry in a new directory.");
                }
                if (status[0] != 0 && Files.exists(results)) FollowupSupport.removeTree(results);
                if (!warnings.isEmpty()) {
                    Files.write(stage.resolve("WARNINGS.md"), warnings);
                    warnings.forEach(err::println);
                }
                manifest.put("analysis_status", status[0] == 0 ? "completed" : status[0] == 3 ? "skipped" : "failed");
            });
            if (status[0] == 0) out.println("Wrote " + Path.of(options.get("out"), "results"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + " See harmony-imaging measure --help and supply a new output directory.");
            return 2;
        }
    }

    private static int[] regions(Map<String,String> options, String labelKey, String rawKey, String pageKey,
                                 String thresholdKey, CellProfilerTiff shape, Map<String,String> hashes) throws IOException {
        if (options.containsKey(labelKey)) return plane(options, labelKey, pageKey, shape, hashes).labels();
        var image = plane(options, rawKey, pageKey, shape, hashes);
        return HarmonyImagingRegions.threshold(image.samples(), image.width(), image.height(),
                FollowupSupport.number(options, thresholdKey, 0));
    }

    private static CellProfilerTiff plane(Map<String,String> options, String key, String pageKey, CellProfilerTiff shape,
                                         Map<String,String> hashes) throws IOException {
        Path file = Path.of(FollowupSupport.required(options, key)).toRealPath();
        if (!Files.isRegularFile(file) || !Files.isReadable(file)) throw new IOException("Expected a readable TIFF at " + file);
        hashes.put(key, FollowupSupport.hash(file));
        var image = CellProfilerTiff.read(file, FollowupSupport.integer(options, pageKey, 1, 1, Integer.MAX_VALUE));
        if (shape != null && (image.width() != shape.width() || image.height() != shape.height()))
            throw new IOException("Plane dimensions differ for --" + key + ". Supply registered, equal-size planes.");
        return image;
    }
}
