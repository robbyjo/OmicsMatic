/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

import org.jlinalg.pipeline.DataFormat;
import org.jlinalg.pipeline.VcfVariantSource;

final class GlnexusOriginal {
    private GlnexusOriginal() {}

    private static final Pattern RELEASE = Pattern.compile("\\bglnexus_cli\\s+\\S+\\s+v1\\.4\\.1(?:-0-g68e25e5[0-9a-f]*)?(?=\\s|$)");

    static void run(Map<String,String> options, Path products, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int timeout = FollowupSupport.integer(options, "timeout", 86400, 1, Integer.MAX_VALUE);
        String chosen = FollowupSupport.required(options, "caller-config");
        String executable = FollowupSupport.executable(options.getOrDefault("glnexus", "glnexus_cli"));
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        var inputs = new LinkedHashMap<String,String>();
        manifest.put("input_sha256", inputs);
        Path scratch = Files.createTempDirectory(products, "joint-call-");
        try {
            var list = AnalysisFileSupport.input(options, "gvcf-list");
            pins.add(list);
            inputs.put("gvcf-list", list.sha256());
            var samples = new LinkedHashSet<String>();
            Path paths = scratch.resolve("gvcfs.list");
            writeList(list.path(), paths, samples, pins, inputs);
            Path probe = scratch.resolve("help.log");
            int probeCode = AnalysisFileSupport.process(List.of(executable, "--help"), probe, scratch, Math.min(60, timeout));
            String banner = readBanner(probe);
            if (probeCode != 0 || banner.isEmpty()) {
                throw new VariantScoreAnalysis.Unavailable("Select the GLnexus 1.4.1 executable with --glnexus. "
                        + AnalysisFileSupport.diagnostic(probe));
            }
            manifest.put("glnexus_version", banner);
            String config = configuration(chosen, scratch, pins, inputs);
            var command = new ArrayList<>(List.of(executable, "--dir", scratch.resolve("GLnexus.DB").toString(),
                    "--config", config));
            manifest.put("caller_config", chosen);
            for (String key : List.of("threads", "mem-gbytes")) {
                if (options.containsKey(key)) {
                    int value = FollowupSupport.integer(options, key, 1, 1, Integer.MAX_VALUE);
                    command.addAll(List.of("--" + key, Integer.toString(value)));
                    manifest.put(key, value);
                }
            }
            if (options.containsKey("bed")) {
                var bed = AnalysisFileSupport.input(options, "bed");
                pins.add(bed);
                inputs.put("bed", bed.sha256());
                command.addAll(List.of("--bed", bed.path().toString()));
            }
            command.addAll(List.of("--list", paths.toString()));
            Path bcf = products.resolve("cohort.bcf");
            Path log = products.resolve("original.log");
            int code = call(command, scratch, bcf, log, timeout);
            if (code != 0) throw new IOException("GLnexus exited with code " + code + ". " + AnalysisFileSupport.diagnostic(log));
            if (readBanner(log).isEmpty()) throw new IOException("GLnexus runtime identity changed after the version check");
            var report = validateBcf(bcf, samples, manifest);
            manifest.put("records", report.records());
            manifest.put("sample_count", report.samples());
            manifest.put("genotype_cells", report.genotypeCells());
            manifest.put("bcf_sha256", report.sourceSha256());
            if (report.records() == 0) warnings.add("GLnexus emitted a valid header and zero variant records. Check the caller preset, intervals and input variants.");
            long paddedAd = (Long) manifest.get("missing_ad_vectors_with_trailing_storage");
            if (paddedAd > 0) warnings.add("GLnexus emitted " + paddedAd + " missing FORMAT/AD sample vectors with extra storage after their terminator. HTSlib reads AD as missing for these samples. The original BCF bytes were preserved.");
            collectWarnings(log, warnings);
            for (var pin : pins) pin.check();
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    static String readBanner(Path log) throws IOException {
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line = reader.readLine()) != null;) {
                var match = RELEASE.matcher(line);
                if (match.find()) return match.group();
            }
        }
        return "";
    }

    static String configuration(String chosen, Path scratch, List<AnalysisFileSupport.Pin> pins,
                                Map<String,String> hashes) throws IOException {
        Path path = Path.of(chosen);
        if (Files.isRegularFile(path) || path.getParent() != null || chosen.endsWith(".yaml") || chosen.endsWith(".yml")) {
            var pin = AnalysisFileSupport.Pin.read(path.toAbsolutePath().normalize());
            Path staged = scratch.resolve("settings.yml"); // 1.4.1 selects file mode by this exact suffix
            Files.copy(pin.path(), staged);
            if (!pin.sha256().equals(FollowupSupport.hash(staged))) throw new IOException("Configuration changed during staging");
            pins.add(pin);
            hashes.put("caller_config", pin.sha256());
            return staged.toString();
        }
        return chosen;
    }

    private static void writeList(Path list, Path destination, Set<String> samples,
                                  List<AnalysisFileSupport.Pin> pins, Map<String,String> inputs) throws IOException {
        var seen = new HashSet<Path>();
        try (var in = Files.newBufferedReader(list); var writer = Files.newBufferedWriter(destination, StandardCharsets.UTF_8)) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) throw new IOException("Blank path in gVCF list " + list);
                Path file = list.getParent().resolve(line).toAbsolutePath().normalize();
                if (!seen.add(file)) throw new IOException("Duplicate gVCF path: " + file);
                var pin = AnalysisFileSupport.Pin.read(file);
                var format = file.toString().endsWith(".bcf") ? DataFormat.BCF : DataFormat.VCF;
                var names = new VcfVariantSource(file, format).metadata().sampleIds();
                if (names.isEmpty()) throw new IOException("Missing sample in gVCF " + file);
                for (String sample : names) {
                    if (!samples.add(sample)) throw new IOException("Duplicate sample in supplied gVCFs: " + sample);
                }
                pins.add(pin);
                inputs.put(file.toString(), pin.sha256());
                writer.write(file.toString());
                writer.write('\n');
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply at least one gVCF in " + list);
    }

    private static int call(List<String> command, Path scratch, Path bcf, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(scratch.toFile())
                    .redirectOutput(bcf.toFile()).redirectError(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start " + command.get(0) + ". Set --glnexus to the installed Linux executable");
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("GLnexus exceeded --timeout. Check available disk space and raise the timeout if needed");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
    }

    static ShapeitBcf.Report validateBcf(Path path, Set<String> samples, Map<String,Object> manifest) throws IOException {
        // The reader streams whole records. Cohort-wide totals may exceed 32-bit limits on WGS inputs.
        var limits = new ShapeitBcf.Limits(samples.size(), Long.MAX_VALUE, Long.MAX_VALUE, Files.size(path),
                Long.MAX_VALUE, Runtime.getRuntime().maxMemory(), Integer.MAX_VALUE, Integer.MAX_VALUE,
                Integer.MAX_VALUE, 65535, 255, Integer.MAX_VALUE, Integer.MAX_VALUE);
        long[] paddedAd = {0};
        var report = ShapeitBcf.read(path, limits, new ShapeitBcf.Visitor() {
            @Override public void header(ShapeitBcf.HeaderView header) throws IOException {
                if (!samples.equals(new HashSet<>(header.samples()))) throw new IOException("Cohort sample identities differ from the gVCF headers");
                manifest.put("sample_order", header.samples());
                for (String line : header.rawText().split("\n")) {
                    for (String key : List.of("GLnexusConfigName", "GLnexusConfigCRC32C", "GLnexusVersion")) {
                        String prefix = "##" + key + "=";
                        if (line.startsWith(prefix)) manifest.put(key, line.substring(prefix.length()));
                    }
                }
            }
            @Override public void row(ShapeitBcf.Row row) throws IOException {
                if (row.format("GT") == null) throw new IOException("Missing GT in cohort BCF at " + row.contig() + " " + row.position());
            }
        }, () -> {}, () -> paddedAd[0]++);
        manifest.put("missing_ad_vectors_with_trailing_storage", paddedAd[0]);
        if (!report.complete()) throw new IOException("Incomplete GLnexus BCF");
        return report;
    }

    private static void collectWarnings(Path log, List<String> warnings) throws IOException {
        int count = 0;
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line = reader.readLine()) != null;) {
                int tag = line.indexOf("[warning]");
                if (tag >= 0 && ++count <= 5) warnings.add("GLnexus: " + line.substring(tag + 9).strip());
            }
        }
        if (count > 5) warnings.add("GLnexus emitted " + count + " warnings. See original.log for all messages.");
    }
}
