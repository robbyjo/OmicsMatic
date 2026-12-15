/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;
import java.util.Set;

/** Morphology of individually aligned human LDL class averages (P028). */
final class MatlabMorphologyCli {
    static final String HELP = """
            matlab-morphology measure --input STACK.mrc --out NEW [--angstrom-per-pixel 1.916015625]
              [--layout matlab-columns|mrc-rows] [--masks true|false]
              Measure each finite float32 MRC2014 section using a 256-bin Otsu threshold and the
              largest 8-connected bright component. Emit measurements.tsv; optional masks are binary PGM files.
              Each section is one class average. Pixel coordinates start at one.
            """;

    private MatlabMorphologyCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")
                || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("measure")) throw new IllegalArgumentException("Unknown operation " + args[0]);
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "angstrom-per-pixel", "layout", "masks"));
            return VariantScoreAnalysis.execute("matlab-morphology", "measure", options, out, err, (dir, manifest, warnings) -> {
                var pin = AnalysisFileSupport.input(options, "input");
                double scale = Double.parseDouble(options.getOrDefault("angstrom-per-pixel", "1.916015625"));
                if (!(scale > 0) || !Double.isFinite(scale)) throw new IOException("Supply a finite positive angstrom-per-pixel");
                String layout = options.getOrDefault("layout", "matlab-columns");
                if (!Set.of("matlab-columns", "mrc-rows").contains(layout)) throw new IOException("Choose matlab-columns or mrc-rows");
                String masks = options.getOrDefault("masks", "false");
                if (!Set.of("true", "false").contains(masks)) throw new IOException("Choose true or false for masks");
                Path maskDir = masks.equals("true") ? Files.createDirectory(dir.resolve("masks")) : null;
                long outside = 0;
                int empty = 0;
                try (var stack = new MatlabMorphology.Stack(pin.path(), layout.equals("matlab-columns"));
                     var table = VariantScoreAnalysis.output(dir, "measurements.tsv", "section", "status", "threshold",
                             "foreground_pixels", "components", "area_pixels", "centroid_x", "centroid_y",
                             "orientation_degrees", "major_pixels", "minor_pixels", "major_angstrom",
                             "minor_angstrom", "average_diameter_angstrom", "eccentricity", "out_of_range_pixels")) {
                    manifest.put("sections", stack.sections);
                    manifest.put("image_width", stack.width);
                    manifest.put("image_height", stack.height);
                    for (int i = 1; i <= stack.sections; ++i) {
                        var m = stack.measure(i);
                        outside += m.outside();
                        if (m.area() == 0) {
                            empty++;
                            table.printRecord(i, "EMPTY", m.threshold(), 0, 0, 0, "NA", "NA", "NA", "NA", "NA",
                                    "NA", "NA", "NA", "NA", m.outside());
                        } else {
                            double major = m.major() * scale;
                            double minor = m.minor() * scale;
                            if (!Double.isFinite(major) || !Double.isFinite(minor))
                                throw new IOException("Scaled axis exceeds finite range in section " + i);
                            table.printRecord(i, "OK", m.threshold(), m.foreground(), m.components(), m.area(),
                                    m.cx(), m.cy(), m.orientation(), m.major(), m.minor(), major, minor,
                                    major / 2 + minor / 2, m.eccentricity(), m.outside());
                        }
                        if (maskDir != null)
                            stack.writeMask(maskDir.resolve(String.format(Locale.ROOT, "section-%05d.pgm", i)), m);
                    }
                }
                if (outside > 0) warnings.add(outside + " float pixels outside [0,1] were clipped for histogram counts. Raw values were compared with the threshold.");
                if (empty > 0) warnings.add(empty + " sections had no foreground. Ellipse measurements are NA for those sections.");
                manifest.put("input_sha256", pin.sha256());
                manifest.put("angstrom_per_pixel", scale);
                manifest.put("layout", layout);
                manifest.put("empty_sections", empty);
                manifest.put("out_of_range_pixels", outside);
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See matlab-morphology --help.");
            return 2;
        }
    }
}
