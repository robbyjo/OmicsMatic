/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** R046 seven-channel gut slide correction and OME BigTIFF pyramid. */
final class OmeCorrectionCli {
    private OmeCorrectionCli() { }

    static final String HELP = """
            ome-correction r046 --input FILE.ome.tif --python PATH --out NEW
              [--sublevels 0..8] [--channel-metadata published|named] [--timeout SECONDS]
              Supply an unsigned 8-bit or 16-bit primary CYX series with DAPI, Opal 570, Opal 690, Opal 480,
              Opal 620, Opal 520 and Sample AF in that order, with physical sizes in micrometres.
              The default requests the authors' eight pyramid sublevels. Choose fewer for small regions.
              The published metadata convention passes the study's channel dictionary. The named option
              encodes names in formal OME Channel metadata. Both modes produce channels.tsv.
              Install pyometiff, opencv-python-headless, tifffile, numpy and imagecodecs in the selected
              interpreter. Output includes corrected.ome.tif and summary.json with complete pixel readback.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("r046")) throw new IllegalArgumentException("Use ome-correction r046");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "python", "out", "sublevels", "channel-metadata", "timeout"));
            return VariantScoreAnalysis.execute("ome-correction", "r046", opts, out, err,
                    (directory, manifest, warnings) -> correct(opts, directory, manifest, warnings));
        } catch (IllegalArgumentException error) {
            err.println("FAIL2. " + error.getMessage() + ". See ome-correction --help.");
            return 2;
        }
    }

    private static void correct(Map<String, String> options, Path directory,
                                Map<String, Object> manifest, List<String> warnings) throws Exception {
        var input = AnalysisFileSupport.input(options, "input");
        int levels = FollowupSupport.integer(options, "sublevels", 8, 0, 8);
        int timeout = FollowupSupport.integer(options, "timeout", 7200, 1, 604800);
        String mode = options.getOrDefault("channel-metadata", "published");
        if (!Set.of("published", "named").contains(mode)) throw new IOException("Choose --channel-metadata published or named");
        var python = FollowupSupport.executable(options.getOrDefault("python", "python"));
        var worker = Files.createTempFile(directory, "ome-correction-", ".py");
        var log = directory.resolve("original.log");
        try {
            try (var source = OmeCorrectionCli.class.getResourceAsStream("/org/jlinalg/omecorrection/worker.py")) {
                if (source == null) throw new IOException("Restore the OmicsMatic package containing the OME correction worker");
                Files.copy(source, worker, StandardCopyOption.REPLACE_EXISTING);
            }
            int exit = AnalysisFileSupport.process(List.of(python, "-B", worker.toAbsolutePath().toString(),
                    input.path().toString(), directory.toAbsolutePath().toString(), Integer.toString(levels), mode),
                    log, directory, timeout);
            if (exit == 3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
            if (exit != 0) throw new IOException("Image correction exited " + exit + ". " + AnalysisFileSupport.diagnostic(log));
        } finally {
            Files.deleteIfExists(worker);
        }
        input.check();
        Path image = directory.resolve("corrected.ome.tif");
        if (!Files.isRegularFile(image) || Files.size(image) < 16) throw new IOException("Missing corrected OME BigTIFF");
        try (var stream = Files.newInputStream(image)) {
            byte[] bytes = stream.readNBytes(8);
            boolean little = Arrays.equals(bytes, new byte[]{73, 73, 43, 0, 8, 0, 0, 0});
            boolean big = Arrays.equals(bytes, new byte[]{77, 77, 0, 43, 0, 8, 0, 0});
            if (!little && !big) throw new IOException("Corrected image is missing a BigTIFF header");
        }
        Path result = directory.resolve("summary.json");
        if (!Files.isRegularFile(result)) throw new IOException("Missing OME pixel verification summary");
        var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
        var pyramid = report.getAsJsonArray("levels");
        if (!report.get("complete_pixel_readback").getAsBoolean() || pyramid.size() != levels + 1
                || !mode.equals(report.get("channel_metadata").getAsString())
                || report.getAsJsonArray("ome_output_names").size() != 8) {
            throw new IOException("The corrected image failed pyramid or channel verification");
        }
        for (var level : pyramid) {
            var plane = level.getAsJsonObject();
            if (plane.getAsJsonArray("shape_cyx").get(0).getAsInt() != 8
                    || plane.getAsJsonArray("channel_sha256").size() != 8) throw new IOException("Invalid channel count in pyramid");
        }
        Path table = directory.resolve("channels.tsv");
        if (!Files.isRegularFile(table) || Files.readAllLines(table).size() != 9) throw new IOException("Missing channel table");
        for (var warning : report.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
        manifest.put("input_sha256", input.sha256());
        manifest.put("output_sha256", FollowupSupport.hash(image));
        manifest.put("pyramid_sublevels", levels);
        manifest.put("channel_metadata", mode);
        manifest.put("versions", report.getAsJsonObject("versions").toString());
    }
}
