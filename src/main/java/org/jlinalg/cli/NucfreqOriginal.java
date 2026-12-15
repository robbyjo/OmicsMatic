/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class NucfreqOriginal {
    static final Set<String> OPTIONS = Set.of("input", "index", "regions", "bed", "minobed", "all",
            "format", "width", "height", "dpi", "ylim", "freey", "legend", "zerostart", "font-size",
            "soft", "minclip", "repeatmasker", "psvsites", "threads", "python", "timeout");
    static final String SOURCE_HASH = "d88a6f187f538766445f14395f482f8cfe7a2a6bf4d16848f52f01ea84820dad";
    private static final String ARCHIVE_HASH = "d502eed7a52a9c8c892b0799062af7b52413d6f469d115d022bbb76517e985a9";

    private NucfreqOriginal() {}

    static List<String> arguments(Map<String,String> options, Map<String,Path> pins) {
        var args = new ArrayList<String>();
        for (String flag : List.of("all", "freey", "legend", "zerostart", "soft")) {
            if (FollowupSupport.bool(options, flag, false)) args.add(flag.equals("all") ? "-a" : "--" + flag);
        }
        for (String key : List.of("threads", "font-size", "minobed")) {
            if (options.containsKey(key)) {
                int minimum = key.equals("minobed") ? 0 : 1;
                int n = FollowupSupport.integer(options, key, minimum, minimum, Integer.MAX_VALUE);
                args.addAll(List.of("--" + key, Integer.toString(n)));
            }
        }
        for (String key : List.of("width", "height", "dpi", "ylim", "minclip")) {
            if (options.containsKey(key)) {
                double n = FollowupSupport.number(options, key, 1);
                if (n < 0 || (n == 0 && !key.equals("minclip")))
                    throw new IllegalArgumentException("Invalid value for --" + key);
                args.addAll(List.of("--" + key, Double.toString(n)));
            }
        }
        for (String key : List.of("bed", "repeatmasker", "psvsites"))
            if (pins.containsKey(key)) args.addAll(List.of("--" + key, pins.get(key).toString()));
        if (options.containsKey("regions")) {
            args.add("--regions");
            for (String item : options.get("regions").split(",", -1)) {
                if (!item.matches(".+:[0-9]+-[0-9]+"))
                    throw new IllegalArgumentException("Use comma-separated zero-based contig:start-end intervals");
                args.add(item);
            }
        }
        return args;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        String format = options.getOrDefault("format", "png");
        if (!Set.of("png", "pdf", "svg").contains(format)) throw new IOException("Select --format png, pdf or svg");
        var pins = new LinkedHashMap<String,Path>();
        if (!options.containsKey("input"))
            throw new VariantScoreAnalysis.Unavailable("Supply a coordinate-sorted BAM with --input");
        for (String key : List.of("input", "index", "bed", "repeatmasker", "psvsites")) {
            if (options.containsKey(key))
                pins.put(key, Path.of(options.get(key)).toAbsolutePath().normalize());
        }
        Path bam = pins.get("input");
        if (!pins.containsKey("index")) {
            // pysam discovers indexes appended to .bam or replacing that extension.
            String stem = bam.toString().replaceFirst("(?i)\\.bam$", "");
            for (String suffix : List.of(".bai", ".csi")) {
                for (Path candidate : List.of(Path.of(bam + suffix), Path.of(stem + suffix))) {
                    if (Files.isRegularFile(candidate) && !pins.containsKey(candidate.toString()))
                        pins.put(candidate.toString(), candidate);
                }
            }
        }
        var hashes = new LinkedHashMap<String,String>();
        for (var entry : pins.entrySet()) {
            Path path = entry.getValue();
            if (!Files.isRegularFile(path) || !Files.isReadable(path))
                throw new VariantScoreAnalysis.Unavailable("Restore the required " + entry.getKey() + " file " + path);
            if (Files.size(path) == 0) throw new IOException("Empty " + entry.getKey() + " file " + path);
            hashes.put(entry.getKey(), FollowupSupport.hash(path));
        }
        manifest.put("input_sha256", hashes);
        var request = new LinkedHashMap<String,Object>();
        request.put("input", bam.toString());
        if (pins.containsKey("index")) request.put("index", pins.get("index").toString());
        request.put("format", format);
        request.put("arguments", arguments(options, pins));
        int threshold = FollowupSupport.integer(options, "minobed", 2, 0, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(options, "timeout", 86400, 1, Integer.MAX_VALUE);
        Path scratch = Files.createDirectory(dir.resolve("runtime"));
        Path log = dir.getParent().resolve("original.log");
        try {
            for (String name : List.of("NucFreq-original.zip", "run_nucfreq.py")) {
                try (var data = NucfreqOriginal.class.getResourceAsStream("/org/jlinalg/cli/nucfreq/" + name)) {
                    if (data == null) throw new IOException("Restore the packaged NucFreq resource " + name);
                    Files.copy(data, scratch.resolve(name));
                }
            }
            if (!ARCHIVE_HASH.equals(FollowupSupport.hash(scratch.resolve("NucFreq-original.zip"))))
                throw new IOException("Unexpected original source archive. Reinstall the packaged OmicsMatic CLI");
            Path worker = scratch.resolve("run_nucfreq.py").toAbsolutePath();
            Path config = Files.writeString(scratch.resolve("request.json"), new Gson().toJson(request));
            manifest.put("worker_sha256", FollowupSupport.hash(worker));
            var command = List.of(FollowupSupport.executable(options.getOrDefault("python", "python")),
                    "-B", worker.toString(), config.toAbsolutePath().toString());
            int code = execute(command, log, scratch, timeout);
            if (code != 0) {
                String diagnostic;
                try (var lines = Files.lines(log)) {
                    diagnostic = lines.filter(line -> !line.isBlank()).reduce((a,b) -> b).orElse("Inspect original.log");
                }
                if (code == 3) throw new VariantScoreAnalysis.Unavailable(diagnostic);
                throw new IOException("Original NucFreq failed. " + diagnostic);
            }
            var runtime = RegenieRuntime.object(scratch.resolve("runtime.json"));
            String figure = "nucfreq." + format;
            if (!SOURCE_HASH.equals(runtime.get("source_sha256")) || !figure.equals(runtime.get("figure"))
                    || !(runtime.get("warnings") instanceof List<?> notes))
                throw new IOException("Incomplete original NucFreq runtime record. Inspect original.log");
            long count = verifyBed(scratch.resolve("discordant.bed"), threshold);
            verifyFigure(scratch.resolve(figure), format);
            for (Object note : notes) warnings.add("NucPlot warning. " + note);
            try (var lines = Files.lines(log)) {
                lines.filter(s -> s.startsWith("Skipping because error:")).distinct().forEach(warnings::add);
            }
            if (count == 0) warnings.add("No positions met --minobed " + threshold
                    + ". Use --minobed 0 to inspect coverage across the requested interval.");
            for (var entry : pins.entrySet()) {
                if (!hashes.get(entry.getKey()).equals(FollowupSupport.hash(entry.getValue())))
                    throw new IOException("Input changed during analysis: " + entry.getValue());
            }
            manifest.put("runtime", runtime);
            manifest.put("reported_positions", count);
            var outputs = new LinkedHashMap<String,String>();
            for (String name : List.of("discordant.bed", figure, "runtime.json")) {
                outputs.put(name, FollowupSupport.hash(scratch.resolve(name)));
                Files.move(scratch.resolve(name), dir.resolve(name));
            }
            manifest.put("output_sha256", outputs);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static int execute(List<String> command, Path log, Path scratch, int timeout) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start Python. Select an installed executable with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, java.util.concurrent.TimeUnit.SECONDS))
                throw new IOException("Original NucFreq exceeded --timeout. Inspect original.log and adjust the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }

    static long verifyBed(Path path, int threshold) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("Missing NucFreq BED. Inspect original.log");
        try (var reader = Files.newBufferedReader(path)) {
            if (!"#contig\tstart\tend\tfirst\tsecond".equals(reader.readLine()))
                throw new IOException("Invalid NucFreq BED header. Inspect original.log");
            long rows = 0;
            for (String line; (line = reader.readLine()) != null; ) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 5 || fields[0].isEmpty()) throw new IOException("Malformed NucFreq BED row");
                long pos = Long.parseLong(fields[1]), end = Long.parseLong(fields[2]);
                long first = Long.parseLong(fields[3]), second = Long.parseLong(fields[4]);
                if (pos < 0 || pos != end || first < second || second < threshold)
                    throw new IOException("Invalid position or ranked counts in NucFreq BED at " + line);
                rows++;
            }
            return rows;
        } catch (NumberFormatException ex) {
            throw new IOException("Expected integer coordinates and counts in NucFreq BED", ex);
        }
    }

    static void verifyFigure(Path file, String format) throws IOException {
        if (!Files.isRegularFile(file) || Files.size(file) < 32)
            throw new IOException("Missing or truncated NucFreq plot. Inspect original.log");
        byte[] prefix, tail;
        try (var input = new java.io.RandomAccessFile(file.toFile(), "r")) {
            prefix = new byte[(int) Math.min(input.length(), 4096)];
            input.readFully(prefix);
            tail = new byte[(int) Math.min(input.length(), 256)];
            input.seek(input.length() - tail.length);
            input.readFully(tail);
        }
        String text = new String(prefix, StandardCharsets.ISO_8859_1);
        String end = new String(tail, StandardCharsets.ISO_8859_1);
        boolean valid = switch (format) {
            case "png" -> Arrays.equals(Arrays.copyOf(prefix, 8),
                    new byte[]{(byte) 137, 80, 78, 71, 13, 10, 26, 10})
                    && text.substring(12, 16).equals("IHDR") && end.substring(end.length() - 8, end.length() - 4).equals("IEND");
            case "pdf" -> text.startsWith("%PDF-") && end.stripTrailing().endsWith("%%EOF");
            case "svg" -> text.contains("<svg") && end.stripTrailing().endsWith("</svg>");
            default -> false;
        };
        if (!valid) throw new IOException("Unexpected or incomplete original plot. Inspect original.log");
    }
}
