/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class CellposeCli {
    private CellposeCli() {}
    private static final String HELP = """
            cellpose segment-original --image IMAGE --model NAME --weights FILE --diameter PIXELS --expected-major 2|3 --out NEW
                Run CPU Cellpose on a prepared 2D microscopy image. Supply local weights and optionally --python PATH.
                Set --channels 0,0 for grayscale. See masks.tif and runtime.json for labels and settings.
                Choose --net-avg true|false or omit it to use the historical default. --normalize true|false.
                Use --expected-version VERSION or --weights-sha256 HEX to check a specific installation or model.
                Threshold and runtime options: --flow-threshold 0.4 --cellprob-threshold 0 --min-size 15 --threads 1 --timeout 3600.
            cellpose expand-labels --labels LABELS.tif --distance PIXELS --out NEW [--plane 1]
                Expand labels to the nearest object in Euclidean pixel distance, preserving IDs. Writes expanded.tif.
            cellpose compare --reference LABELS.tif --prediction LABELS.tif --out NEW
                Supply aligned masks with background label zero. Default --thresholds 0.5,0.75,0.9.
                Set --reference-plane and --prediction-plane for stacks (default 1, one-based).
                scores.tsv reports one-to-one counts and AP. matches.tsv, objects.tsv and overlaps.tsv preserve IDs.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        boolean compare = op.equals("compare");
        boolean expand = op.equals("expand-labels");
        if (!compare && !expand && !op.equals("segment-original")) {
            err.println("FAIL2. Unknown Cellpose operation. See cellpose --help.");
            return 2;
        }
        Set<String> allowed = compare ? Set.of("out","reference","prediction","reference-plane","prediction-plane","thresholds")
                : expand ? Set.of("out","labels","distance","plane") : CellposeOriginal.OPTIONS;
        try {
            var settings = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("Cellpose", op, settings, out, err, (dir, manifest, warnings) -> {
                if (compare) compare(settings, dir, manifest, warnings);
                else if (expand) CellposeLabelExpansion.run(settings, dir, manifest, warnings);
                else CellposeOriginal.run(settings, dir, manifest, warnings);
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See cellpose --help.");
            return 2;
        }
    }

    private static void compare(Map<String,String> settings, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Path reference = file(settings, "reference"), prediction = file(settings, "prediction");
        int rplane = FollowupSupport.integer(settings, "reference-plane", 1, 1, Integer.MAX_VALUE);
        int pplane = FollowupSupport.integer(settings, "prediction-plane", 1, 1, Integer.MAX_VALUE);
        var thresholds = new ArrayList<Double>();
        for (String str : settings.getOrDefault("thresholds", "0.5,0.75,0.9").split(",", -1)) {
            double t = FollowupSupport.finite(str.strip(), "IoU threshold");
            if (t <= 0 || t > 1 || thresholds.contains(t))
                throw new IOException("Supply distinct IoU thresholds greater than zero and at most one");
            thresholds.add(t);
        }
        manifest.put("reference_sha256", FollowupSupport.hash(reference));
        manifest.put("prediction_sha256", FollowupSupport.hash(prediction));
        manifest.put("reference_plane", rplane);
        manifest.put("prediction_plane", pplane);
        manifest.put("iou_thresholds", thresholds);
        var ref = CellProfilerTiff.read(reference, rplane);
        var pred = CellProfilerTiff.read(prediction, pplane);
        manifest.put("width", ref.width());
        manifest.put("height", ref.height());
        CellposeMaskComparison.compare(ref, pred, thresholds, dir, warnings);
    }
    static Path file(Map<String,String> options, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p))
            throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " file. Supply the intended file at " + p);
        return p;
    }
}
