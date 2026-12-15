/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Scoped calls to the installed OpenCV Python APIs for numeric grids and static images. */
final class OpenCvImageCli {
    private OpenCvImageCli() { }
    static final String HELP = """
            opencv-image resize-original --input MATRIX.tsv --rows N --cols N [--interpolation linear|nearest|area|cubic|lanczos4]
            opencv-image tps-original --input POINTS.tsv --landmarks PAIRS.tsv [--regularization 0]
            opencv-image overlap-original|centroids-original --input CHANNEL_A --second CHANNEL_B
              --thresholds LOW,MID,HIGH [--thresholds-b LOW,MID,HIGH] --min-area N --max-area N
              [--connectivity 4|8 for centroids-original]
            opencv-image opening-original --input IMAGE --threshold N --blur-size ODD --opening-size ODD
              --smoothing gaussian|box --kernel ellipse|rect|cross
            All operations require --out NEW. Optional --python EXEC, --expected-version CV2_RELEASE, --timeout SECONDS.
            Matrix TSV input has no header. Images are 8-bit grayscale, BGR or BGRA. TPS needs opencv-contrib-python.
            Points header: id,x,y. Landmarks: id,source_x,source_y,target_x,target_y. Separate columns with tabs.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> allowed = new HashSet<>(Set.of("input", "out", "python", "expected-version", "timeout"));
            allowed.addAll(switch (op) {
                case "resize-original" -> Set.of("rows", "cols", "interpolation");
                case "tps-original" -> Set.of("landmarks", "regularization");
                case "overlap-original" -> Set.of("second", "thresholds", "thresholds-b", "min-area", "max-area");
                case "centroids-original" -> Set.of("second", "thresholds", "thresholds-b", "min-area", "max-area", "connectivity");
                case "opening-original" -> Set.of("threshold", "smoothing", "blur-size", "opening-size", "kernel");
                default -> throw new IllegalArgumentException("Unknown OpenCV operation " + op);
            });
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("opencv-image", op, opts, out, err, (dir, manifest, warnings) -> {
                var request = new HashMap<>(opts);
                var inputs = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
                inputs.put("input", AnalysisFileSupport.input(opts, "input"));
                if (op.equals("tps-original")) inputs.put("landmarks", AnalysisFileSupport.input(opts, "landmarks"));
                if (op.equals("overlap-original") || op.equals("centroids-original"))
                    inputs.put("second", AnalysisFileSupport.input(opts, "second"));
                for (var entry : inputs.entrySet()) request.put(entry.getKey(), entry.getValue().path().toString());
                request.put("operation", op);
                request.put("out", dir.toAbsolutePath().toString());
                int timeout = AnalysisFileSupport.positive(opts.getOrDefault("timeout", "600"), "timeout");
                String python = opts.getOrDefault("python", "python3");
                if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().toString();
                Path stage = Files.createTempDirectory(dir, ".opencv-");
                try {
                    Path script = stage.resolve("run.py");
                    try (var resource = OpenCvImageCli.class.getResourceAsStream("/org/jlinalg/opencv_image/run.py")) {
                        if (resource == null) throw new IOException("Missing packaged OpenCV worker");
                        Files.copy(resource, script);
                    }
                    Path arguments = stage.resolve("request.json");
                    Files.writeString(arguments, new Gson().toJson(request));
                    Path log = stage.resolve("worker.log");
                    int status = AnalysisFileSupport.process(List.of(python, "-I", "-B", script.toAbsolutePath().toString(),
                            arguments.toAbsolutePath().toString()), log, stage, timeout);
                    if (status == 3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
                    if (status != 0) throw new IOException("OpenCV failed. " + AnalysisFileSupport.diagnostic(log));
                    var receipt = JsonParser.parseString(Files.readString(dir.resolve("runtime.json"))).getAsJsonObject();
                    String version = receipt.get("opencv_version").getAsString();
                    if (!receipt.get("operation").getAsString().equals(op) || version.isBlank()
                            || (opts.containsKey("expected-version") && !opts.get("expected-version").equals(version)))
                        throw new IOException("OpenCV version or operation did not match the request");
                    var products = receipt.getAsJsonObject("output_sha256");
                    Set<String> expected = switch (op) {
                        case "resize-original" -> Set.of("matrix.tsv");
                        case "tps-original" -> Set.of("points.tsv");
                        case "overlap-original" -> Set.of("a-mask.png", "b-mask.png", "intersection.png", "overlap.tsv");
                        case "centroids-original" -> Set.of("a-mask.png", "b-mask.png", "centroids.tsv");
                        default -> Set.of("opened.png");
                    };
                    if (!products.keySet().equals(expected)) throw new IOException("Incomplete OpenCV output inventory");
                    for (String name : expected)
                        if (!FollowupSupport.hash(dir.resolve(name)).equals(products.get(name).getAsString()))
                            throw new IOException("OpenCV output digest mismatch for " + name);
                    manifest.put("opencv_version", version);
                    manifest.put("numpy_version", receipt.get("numpy_version").getAsString());
                    for (var w : receipt.getAsJsonArray("warnings")) warnings.add(w.getAsString());
                    for (var entry : inputs.entrySet()) {
                        entry.getValue().check();
                        manifest.put(entry.getKey() + "_sha256", entry.getValue().sha256());
                    }
                } finally {
                    FollowupSupport.removeTree(stage);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See opencv-image --help.");
            return 2;
        }
    }
}
