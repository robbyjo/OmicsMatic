/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Original classic GERMLINE 1.5.3 on phased PLINK PED/MAP files. */
final class ClassicGermlineOriginal {
    private ClassicGermlineOriginal() {}

    static final String HEADER = "family1\tid1\tfamily2\tid2\tchromosome\tstart_bp\tend_bp\tstart_marker\tend_marker\tmarkers\tlength\tunit\tmismatches\thom1\thom2";
    private static final String BINARY_SHA = "e916edb0150c7fbabf197d2ab0da4b97e20e5dfc66076836a706ee2a8bebc7e0";
    private static final String INSTALL = "On Linux x86-64 run tools/literature/germline-ibd/install_original.py in a fresh directory and supply --germline PATH.";
    private static final Set<String> OPTIONS = Set.of("ped","map","out","germline","bits","min-length","err-hom","err-het","extension","haploid","timeout-seconds");
    private static final String HELP = """
            germline-ibd original --ped FILE --map FILE --out NEW [--germline PATH]
              [--bits 128] [--min-length 3] [--err-hom 1] [--err-het 0]
              [--extension haplotype|genotype] [--haploid true|false] [--timeout-seconds 3600]
            Supply a phased PED file and a sorted four-column PLINK MAP file for one chromosome.
            The raw segments.match and headered segments.tsv retain the unit of every length (cM or MB).
            See WARNINGS.md if an input or original executable is unavailable or no intervals pass.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help","--help","-h").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("germline-ibd", "original", options, out, err,
                    (dir, manifest, warnings) -> execute(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See germline-ibd original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var settings = ClassicGermlineCli.settings(options);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, 604800);
        Path ped = input(options, "ped");
        Path map = input(options, "map");
        Path exe;
        try {
            exe = BridgePrsOriginal.executable(options.getOrDefault("germline", "germline"));
        } catch (NoSuchFileException ex) {
            throw new VariantScoreAnalysis.Unavailable(ex.getMessage() + ". " + INSTALL);
        }
        var files = Map.of("ped", ped, "map", map, "germline", exe);
        var hashes = new TreeMap<String,String>();
        for (var entry : files.entrySet()) hashes.put(entry.getKey(), FollowupSupport.hash(entry.getValue()));
        if (!BINARY_SHA.equals(hashes.get("germline")))
            warnings.add("Executable digest differs from the Linux x86-64 1.5.3 archive. Confirm your build used the original release and review the recorded digest.");

        Path preparedPed = dir.resolve("input.ped").toAbsolutePath();
        writeCanonicalPed(ped, preparedPed);
        Path preparedMap = plain(map, dir.resolve("input.map"));
        var panel = ClassicGermlineInput.read(preparedPed, preparedMap);
        var command = new ArrayList<>(List.of(exe.toString(), "-silent", "-bits", Integer.toString(settings.bits()),
                "-min_m", Double.toString(settings.minLength()), "-err_hom", Integer.toString(settings.errHom()),
                "-err_het", Integer.toString(settings.errHet()), settings.haplotypeExtension() ? "-h_extend" : "-g_extend"));
        if (settings.haploid()) command.add("-haploid");
        command.addAll(List.of("-input", preparedPed.toString(), preparedMap.toString(), "-output", "segments"));
        Process child;
        try {
            child = new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("runtime.log").toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Could not start classic GERMLINE. " + INSTALL);
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Classic GERMLINE exceeded --timeout-seconds. Check the cohort size and timeout");
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
            }
        }
        if (child.exitValue() == 126 || child.exitValue() == 127)
            throw new VariantScoreAnalysis.Unavailable("The original runtime or a required shared library could not be loaded. " + INSTALL);
        Path raw = dir.resolve("segments.match");
        Path log = dir.resolve("segments.log");
        long expected = completed(child.exitValue(), log);
        if (!Files.isRegularFile(raw)) throw new IOException("GERMLINE finished without a segments.match output");
        long[] counts = normalize(raw, dir.resolve("segments.tsv"));
        if (counts[0] != expected) throw new IOException("Output row count differs from the original completion log");
        if (expected == 0) warnings.add("No segments passed. Review map units, phasing, slice size, mismatch allowances and the minimum segment length.");
        if (counts[1] > 0) warnings.add(counts[1] + " segment lengths use physical megabases (MB). Check the unit column and supply a supported genetic map for cM comparisons.");

        for (var entry : files.entrySet())
            if (!FollowupSupport.hash(entry.getValue()).equals(hashes.get(entry.getKey())))
                throw new IOException("Input changed during original execution: " + entry.getKey());
        if (!preparedPed.equals(ped)) Files.delete(preparedPed);
        if (!preparedMap.equals(map)) Files.delete(preparedMap);
        manifest.put("release", "1.5.3");
        manifest.put("input_sha256", hashes);
        manifest.put("source_archive_sha256", "fd54d81ddcf2c20a5ad1741d8ccd87c23b440070b2dbff13fee2b7bd4b873378");
        manifest.put("samples", panel.people.size());
        manifest.put("markers", panel.markers.size());
        manifest.put("segments", expected);
        manifest.put("physical_mb_segments", counts[1]);
        manifest.put("upstream_exit", child.exitValue());
        manifest.put("bits", settings.bits());
        manifest.put("minimum_length", settings.minLength());
        manifest.put("err_hom", settings.errHom());
        manifest.put("err_het", settings.errHet());
        manifest.put("extension", settings.haplotypeExtension() ? "haplotype" : "genotype");
        manifest.put("haploid", settings.haploid());
    }

    private static Path input(Map<String,String> options, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " input " + path);
        return path;
    }

    static void writeCanonicalPed(Path input, Path target) throws IOException {
        // The original seeks four bytes per marker inside each genotype row.
        try (var source = FollowupSupport.textReader(input); var out = Files.newBufferedWriter(target)) {
            for (String line; (line = source.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                for (int i = 6; i < fields.length; i++) {
                    if (fields[i].length() != 1 || fields[i].charAt(0) > 127)
                        throw new IOException("Classic GERMLINE requires one ASCII character per PED allele. Recode the biallelic genotypes while preserving phase");
                }
                out.write(String.join(" ", fields));
                out.write('\n');
            }
        }
    }

    private static Path plain(Path input, Path target) throws IOException {
        try (var source = new BufferedInputStream(Files.newInputStream(input))) {
            source.mark(2);
            if (source.read() != 0x1f || source.read() != 0x8b) return input;
            source.reset();
            try (var uncompressed = new GZIPInputStream(source)) { Files.copy(uncompressed, target); }
        }
        return target.toAbsolutePath();
    }

    static long completed(int code, Path log) throws IOException {
        if (code != 1 || !Files.isRegularFile(log))
            throw new IOException("Classic GERMLINE did not finish (exit " + code + "). Check the 1.5.3 runtime and the PED/MAP files");
        String text = Files.readString(log);
        var count = Pattern.compile("(?m)^Total IBD segments:\\s*([0-9]+)\\s*$").matcher(text);
        var clock = Pattern.compile("(?m)^Total runtime \\(sec\\):\\s*([0-9]+)\\s*$").matcher(text);
        if (!text.contains("Welcome to GERMLINE") || !count.find() || !clock.find())
            throw new IOException("Incomplete original log. Check available memory, disk space and runtime version");
        return Long.parseLong(count.group(1));
    }

    static long[] normalize(Path raw, Path target) throws IOException {
        long rows = 0, physical = 0;
        try (var reader = Files.newBufferedReader(raw); var table = Files.newBufferedWriter(target)) {
            table.write(HEADER);
            table.newLine();
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = line.strip().split("\\s+");
                if (f.length != 15 || !Set.of("cM","MB").contains(f[11])
                        || Long.parseLong(f[5]) > Long.parseLong(f[6]) || Integer.parseInt(f[9]) <= 0
                        || !Double.isFinite(Double.parseDouble(f[10])) || Double.parseDouble(f[10]) < 0
                        || Integer.parseInt(f[12]) < 0 || !Set.of("0","1").contains(f[13]) || !Set.of("0","1").contains(f[14]))
                    throw new IOException("Malformed original segment at row " + (rows + 1));
                if (f[11].equals("MB")) physical++;
                table.write(String.join("\t", f));
                table.newLine();
                rows++;
            }
        }
        return new long[]{rows, physical};
    }
}
