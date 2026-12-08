/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the unmodified r1206 caller in a child JVM, isolated from the application's VCF stack. */
final class IbdseqOriginal {
    private IbdseqOriginal() {}

    static final String HELP = """
        ibdseq detect --vcf FILE[.gz] --out NEW [--chrom CHROM[:START-END]]
          [--exclude-samples FILE] [--exclude-markers FILE] [--min-alleles 2]
          [--ibd-lod 3] [--ibd-trim 0] [--error-max 0.001] [--error-prop 0.25]
          [--r2-window 500] [--r2-max 0.15] [--threads 1] [--debug true|false]
          [--heap-mb N] [--timeout-seconds N]
        Call IBD and HBD segments from unphased diploid GTs with bundled IBDseq r1206.
        Multiallelic markers are supported. The default chromosome is the first in the VCF.
        Marker exclusions accept marker IDs or CHROM:POS. Coordinates are 1-based inclusive.
        The original calls and LD exclusions are segments.ibd, segments.hbd and segments.r2.filtered.
        """;
    private static final String RESOURCE = "/org/jlinalg/omics/ibdseq/ibdseq-r1206.jar";
    private static final String SRC_SHA256 = "a835c7282444d8920109362ca012f9a9ac1eb54665d34fb0ca0380a3e0fed8ec";
    private static final Set<String> OPTIONS = Set.of("vcf", "out", "exclude-samples", "exclude-markers",
            "chrom", "min-alleles", "ibd-lod", "ibd-trim", "error-max", "error-prop", "r2-window",
            "r2-max", "threads", "debug", "heap-mb", "timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help", "-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("IBDseq", "detect", options, out, err,
                    (dir, manifest, warnings) -> detect(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ibdseq detect --help.");
            return 2;
        }
    }

    private static String floating(Map<String,String> options, String key, String fallback, float min, float max) {
        String text = options.getOrDefault(key, fallback);
        float value = Float.parseFloat(text);
        if (!Float.isFinite(value) || value < min || value > max)
            throw new IllegalArgumentException("Value outside the IBDseq r1206 range for --" + key);
        return text;
    }

    private static List<String> settings(Map<String,String> o) {
        var args = new ArrayList<String>();
        if (o.containsKey("chrom")) args.add("chrom=" + FollowupSupport.required(o, "chrom"));
        args.add("minalleles=" + FollowupSupport.integer(o, "min-alleles", 2, 2, Integer.MAX_VALUE));
        args.add("ibdlod=" + floating(o, "ibd-lod", "3.0", Float.MIN_VALUE, Float.MAX_VALUE));
        args.add("ibdtrim=" + floating(o, "ibd-trim", "0.0", 0, Float.MAX_VALUE));
        args.add("errormax=" + floating(o, "error-max", "0.001", 0, 1));
        args.add("errorprop=" + floating(o, "error-prop", "0.25", 0, Float.MAX_VALUE));
        args.add("r2window=" + FollowupSupport.integer(o, "r2-window", 500, 0, Integer.MAX_VALUE));
        args.add("r2max=" + floating(o, "r2-max", "0.15", 0, 1));
        args.add("nthreads=" + FollowupSupport.integer(o, "threads", 1, 1, Integer.MAX_VALUE));
        args.add("debug=" + FollowupSupport.bool(o, "debug", false));
        return args;
    }

    private static long rowCount(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("IBDseq omitted " + path.getFileName() + ". See caller.log");
        try (var lines = Files.lines(path)) { return lines.count(); }
    }

    private static void detect(Map<String,String> options, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws Exception {
        var args = settings(options);
        int timeout = options.containsKey("timeout-seconds")
                ? FollowupSupport.integer(options, "timeout-seconds", 1, 1, Integer.MAX_VALUE) : 0;
        var inputs = new LinkedHashMap<String,Path>();
        for (String key : List.of("vcf", "exclude-samples", "exclude-markers")) {
            if (!key.equals("vcf") && !options.containsKey(key)) continue;
            Path path = SpageCli.input(options, key, manifest).toAbsolutePath().normalize();
            inputs.put(key, path);
            String name = key.equals("vcf") ? "gt" : key.replace("-", "");
            args.add(name + "=" + path);
        }
        args.add("out=segments");
        var java = Path.of(System.getProperty("java.home"), "bin",
                System.getProperty("os.name").toLowerCase(Locale.ROOT).startsWith("windows") ? "java.exe" : "java");
        if (!Files.isExecutable(java)) throw new VariantScoreAnalysis.Unavailable("Install a complete Java runtime with its bin/java launcher");
        var cmd = new ArrayList<String>();
        cmd.add(java.toString());
        if (options.containsKey("heap-mb"))
            cmd.add("-Xmx" + FollowupSupport.integer(options, "heap-mb", 1, 1, Integer.MAX_VALUE) + "m");

        Path jar = dir.resolve("ibdseq-r1206.jar");
        try (var in = IbdseqOriginal.class.getResourceAsStream(RESOURCE)) {
            if (in == null) throw new VariantScoreAnalysis.Unavailable("Rebuild or reinstall OmicsMatic with the bundled IBDseq r1206 resource");
            Files.copy(in, jar);
        }
        Path log = dir.getParent().resolve("caller.log");
        try {
            cmd.addAll(List.of("-jar", jar.toAbsolutePath().toString()));
            cmd.addAll(args);
            manifest.put("caller", "IBDseq r1206");
            manifest.put("upstream_source_sha256", SRC_SHA256);
            manifest.put("bundled_jar_sha256", FollowupSupport.hash(jar));
            manifest.put("upstream_arguments", args);
            Process process = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
            try {
                if (timeout != 0 && !process.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("IBDseq reached --timeout-seconds. Inspect caller.log and allow more time");
                if (process.waitFor() != 0)
                    throw new IOException("IBDseq exited with code " + process.exitValue() + ". Inspect caller.log for the upstream diagnostic");
            } finally {
                if (process.isAlive()) process.destroyForcibly().waitFor();
            }
            Path report = dir.resolve("segments.log");
            if (!Files.isRegularFile(report)) throw new IOException("IBDseq omitted its report. Inspect caller.log");
            try (var lines = Files.lines(report)) {
                if (lines.noneMatch(line -> line.startsWith("End Time ")))
                    throw new IOException("IBDseq stopped before its final summary. Inspect caller.log");
            }
            long ibd = rowCount(dir.resolve("segments.ibd"));
            long hbd = rowCount(dir.resolve("segments.hbd"));
            manifest.put("ibd_segments", ibd);
            manifest.put("hbd_segments", hbd);
            manifest.put("ld_filtered_markers", rowCount(dir.resolve("segments.r2.filtered")));
            if (ibd == 0 && hbd == 0)
                warnings.add("IBDseq completed with zero IBD and zero HBD segments. Inspect segments.log for analyzed markers and samples.");
            for (var input : inputs.entrySet())
                if (!Objects.equals(FollowupSupport.hash(input.getValue()), manifest.get(input.getKey() + "_sha256")))
                    throw new IOException("Input changed during IBDseq detection: --" + input.getKey());
        } finally {
            Files.deleteIfExists(jar);
        }
    }
}
