/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Set;

final class ImageStudioCli {
    private ImageStudioCli() {}
    private static final String HELP = """
            image-studio acquisition --directory SAVED_ACQUISITION [--encoding linear|binary16-bits] --out NEW_DIR
            image-studio measure --channels channels.tsv --regions regions.tsv --background user|average|median|none
                                 [--border-width 1..5] [--border-sides all|top-bottom|left-right]
                                 [--normalization-channel NAME] --out NEW_DIR
            image-studio normalize --bands bands.tsv --normalization-channel NAME --out NEW_DIR

            Channel TSV columns: channel, path, page (1-based), encoding (linear, binary16, or binary16-bits).
            Supply grayscale TIFFs with known intensity units. Paths resolve relative to their table.
            Region TSV columns: lane, band, channel, role (band/background), x, y, width, height.
            Rectangles use a zero-based upper-left origin. For label TIFFs use mask, label and optional
            mask_page instead of the four rectangle columns. User background averages the per-shape means
            in each channel. Local borders require rectangles. None reports total and leaves signal undefined.
            Band TSV columns: lane, band, channel, signal, optional image. An original tab-separated
            export with Image Name, Lane Name, Name, Channel and Signal is also accepted.
            Look for bands.tsv and manifest.yaml. Missing inputs skip with exit 3. Invalid inputs exit 2.
            WARNINGS.md gives recovery steps. See docs/literature/image-studio/README.md for the supported scope.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])
                || args.length==2 && Set.of("--help","-h").contains(args[1])) {
            out.print(HELP);
            return 0;
        }
        String operation=args[0];
        if (operation.equals("acquisition")) return ImageStudioAcquisition.run(Arrays.copyOfRange(args,1,args.length),out,err);
        boolean measure=operation.equals("measure");
        if (!measure && !operation.equals("normalize")) {
            err.println("FAIL2. Unknown Image Studio operation. See image-studio --help.");
            return 2;
        }
        try {
            var allowed=measure ? Set.of("channels","regions","background","normalization-channel","border-width","border-sides","out")
                    : Set.of("bands","normalization-channel","out");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("image-studio",operation,opts,out,err,(dir,manifest,warnings)->{
                var inputs=new ImageStudioRegions.Inputs();
                String reference=opts.containsKey("normalization-channel") || !measure
                        ? FollowupSupport.required(opts,"normalization-channel") : null;
                List<ImageStudioBands.Band> bands;
                if (measure) {
                    String mode=FollowupSupport.required(opts,"background");
                    if (mode.equals("lane")) throw new VariantScoreAnalysis.Unavailable(
                            "Lane fitting requires Image Studio. Export its computed Signal column and use image-studio normalize");
                    if (!Set.of("user","average","median","none").contains(mode))
                        throw new IllegalArgumentException("Choose user, average, median or none for --background");
                    boolean local=mode.equals("average") || mode.equals("median");
                    if (!local && (opts.containsKey("border-width") || opts.containsKey("border-sides")))
                        throw new IllegalArgumentException("Border settings require average or median background");
                    int width=FollowupSupport.integer(opts,"border-width",3,1,5);
                    String sides=opts.getOrDefault("border-sides","all");
                    if (!Set.of("all","top-bottom","left-right").contains(sides))
                        throw new IllegalArgumentException("Choose all, top-bottom or left-right for --border-sides");
                    bands=ImageStudioRegions.measure(inputs.track(Path.of(FollowupSupport.required(opts,"channels"))),
                            inputs.track(Path.of(FollowupSupport.required(opts,"regions"))),inputs,mode,width,sides);
                    if (mode.equals("none")) warnings.add("Background None leaves Signal undefined. Use Total for external analysis or select a documented background method.");
                } else bands=ImageStudioBands.read(inputs.track(Path.of(FollowupSupport.required(opts,"bands"))));
                ImageStudioBands.write(dir,bands,reference,measure,warnings);
                manifest.put("source_files_sha256",inputs.verify());
                manifest.put("band_rows",bands.size());
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See image-studio --help.");
            return 2;
        }
    }
}
