/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class CellposeOriginal {
    private CellposeOriginal() {}
    static final Set<String> OPTIONS = Set.of("out", "image", "model", "weights", "weights-sha256", "diameter",
            "channels", "flow-threshold", "cellprob-threshold", "min-size", "threads", "python", "expected-major",
            "expected-version", "timeout", "net-avg", "normalize");
    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path image = CellposeCli.file(options, "image"), weights = CellposeCli.file(options, "weights");
        String weightHash = FollowupSupport.hash(weights);
        if (options.containsKey("weights-sha256") && !weightHash.equalsIgnoreCase(options.get("weights-sha256")))
            throw new IOException("Weight SHA-256 disagrees with --weights-sha256. Restore the specified model file");
        String model = FollowupSupport.required(options, "model");
        if (!Set.of("nuclei","cyto","cyto2","cyto3","custom").contains(model))
            throw new IOException("Supply a supported model name or custom for a compatible trained model");
        String major = FollowupSupport.required(options, "expected-major");
        if (!major.equals("2") && !major.equals("3")) throw new IOException("Choose --expected-major 2 or 3");
        double diameter = FollowupSupport.finite(FollowupSupport.required(options,"diameter"), "diameter");
        String channels = options.getOrDefault("channels", "0,0");
        if (!(diameter > 0) || !channels.matches("[0-3],[0-3]"))
            throw new IOException("Supply a positive diameter in pixels and two channel codes in 0..3, e.g. --channels 0,0");
        double flow = FollowupSupport.number(options,"flow-threshold",0.4);
        double probability = FollowupSupport.number(options,"cellprob-threshold",0);
        if (!Double.isFinite(flow) || flow < 0 || !Double.isFinite(probability))
            throw new IOException("Supply a finite nonnegative flow threshold and a finite cell-probability threshold");
        int threads = FollowupSupport.integer(options,"threads",1,1,Integer.MAX_VALUE);
        int minimum = FollowupSupport.integer(options,"min-size",15,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(options,"timeout",3600,1,Integer.MAX_VALUE);
        String python = options.getOrDefault("python","python");
        manifest.put("image_sha256",FollowupSupport.hash(image));
        manifest.put("weights_sha256",weightHash);
        manifest.put("expected_major",major);
        Path worker = dir.resolve("segment.py"), log = dir.resolve("runtime.log");
        try (var stream = CellposeOriginal.class.getResourceAsStream("/org/jlinalg/cellpose/segment.py")) {
            if (stream == null) throw new IOException("Cellpose worker missing from package. Restore the full OmicsMatic JAR");
            Files.copy(stream, worker);
        }
        try {
            var command = new ArrayList<>(List.of(python, "-B", worker.toAbsolutePath().toString(),
                    "--image",image.toString(),"--out",dir.toAbsolutePath().toString(),"--weights",weights.toString(),
                    "--model",model,"--diameter",Double.toString(diameter),"--channels",channels,
                    "--flow-threshold",Double.toString(flow),"--cellprob-threshold",Double.toString(probability),
                    "--threads",Integer.toString(threads),"--min-size",Integer.toString(minimum),"--expected-major",major));
            for (String setting : List.of("net-avg","normalize")) {
                if (options.containsKey(setting)) {
                    String value = options.get(setting);
                    boolean automatic = setting.equals("net-avg") && value.equals("auto");
                    if (!automatic && !Set.of("true","false").contains(value))
                        throw new IOException("--" + setting + " requires true or false" + (setting.equals("net-avg") ? " or auto" : ""));
                    command.add("--" + setting);
                    command.add(value);
                }
            }
            if (options.containsKey("expected-version")) {
                command.add("--expected-version");
                command.add(options.get("expected-version"));
            }
            ProcessBuilder builder = new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(log.toFile());
            builder.environment().put("PYTHONIOENCODING","utf-8");
            Process child;
            try { child = builder.start(); }
            catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start " + python + ". Supply --python with Cellpose " + major + " installed"); }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("Cellpose exceeded " + timeout + " seconds. Check the input size and increase --timeout as needed");
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly();
                    child.waitFor();
                }
            }
            int status = child.exitValue();
            if (status != 0) {
                String detail = tail(log);
                if (status == 3) throw new VariantScoreAnalysis.Unavailable("Cellpose runtime or model unavailable. " + detail);
                throw new IOException("Cellpose exited " + status + ". " + detail);
            }
            checkOutputs(dir, options, manifest, warnings);
        } finally {
            Files.deleteIfExists(worker);
        }
    }
    private static String tail(Path log) throws IOException {
        try (var input = new RandomAccessFile(log.toFile(), "r")) {
            byte[] bytes = new byte[(int)Math.min(8192, input.length())];
            input.seek(input.length() - bytes.length);
            input.readFully(bytes);
            return new String(bytes, StandardCharsets.UTF_8).strip();
        }
    }
    private static void checkOutputs(Path dir, Map<String,String> options, Map<String,Object> manifest,
                                     List<String> warnings) throws IOException {
        Path mask = dir.resolve("masks.tif"), runtime = dir.resolve("runtime.json");
        if (!Files.isRegularFile(mask) || !Files.isRegularFile(runtime))
            throw new IOException("The worker completed without the label TIFF or runtime record. Check the Python environment");
        com.google.gson.JsonObject metadata;
        try (var reader = Files.newBufferedReader(runtime)) {
            metadata = com.google.gson.JsonParser.parseReader(reader).getAsJsonObject();
        }
        String version = metadata.get("cellpose_version").getAsString();
        if (!version.startsWith(options.get("expected-major") + ".") ||
                options.containsKey("expected-version") && !version.equals(options.get("expected-version")))
            throw new VariantScoreAnalysis.Unavailable("Installed Cellpose " + version + " does not match. Select the correct --python");
        String maskHash = FollowupSupport.hash(mask);
        if (!maskHash.equals(metadata.get("mask_sha256").getAsString()) ||
                !manifest.get("image_sha256").equals(metadata.get("image_sha256").getAsString()) ||
                !manifest.get("weights_sha256").equals(metadata.get("weights_sha256").getAsString()))
            throw new IOException("Cellpose input or output checksum changed during analysis");
        var plane = CellProfilerTiff.read(mask, 1);
        if (plane.width() != metadata.get("width").getAsInt() || plane.height() != metadata.get("height").getAsInt())
            throw new IOException("Mask geometry disagrees with the worker's image dimensions");
        Set<Long> objects = new HashSet<>();
        double[] row = new double[plane.width()];
        for (int y = 0; y < plane.height(); y++) {
            plane.sampleRow(y, row);
            for (int x = 0; x < row.length; x++) {
                if (row[x] != 0 && (x == 0 || row[x] != row[x - 1]))
                    objects.add(CellposeMaskComparison.label(row[x], x, y));
            }
        }
        if (objects.size() != metadata.get("object_count").getAsInt())
            throw new IOException("Mask label count disagrees with runtime.json");
        manifest.put("cellpose_version", version);
        manifest.put("mask_sha256", maskHash);
        manifest.put("objects", objects.size());
        if (metadata.has("warnings")) for (var warning : metadata.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
    }
}
