/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Run the external 1.40 calculator, PLINK block caller and Perl SVG renderer. */
final class LdBlockShowOriginal {
    private static final String STOCK = "d1a849ffb8b9c0ca6f47f6a0b53e1f9e182d0b8cc70b0376fae4d2929a51af9d";
    private static final Pattern REGION = Pattern.compile("([A-Za-z0-9_.-]+):(\\d+)-(\\d+)");
    private static final Set<String> OPTIONS = Set.of("vcf", "region", "out", "runtime-dir", "exe-sha256",
            "samples", "measure", "block-method", "maf", "missing", "het", "hwe", "block-ld",
            "block-ratio", "tag-ld", "min-block-bp", "timeout-seconds");
    private static final String HELP = """
            ldblockshow plot-original --vcf FILE[.gz] --region CHR:START-END --runtime-dir BIN_DIR --out NEW
              [--samples IDS.txt] [--measure dprime|r2|both] [--block-method gabriel|spine|cutoff|none]
              [--maf 0.05] [--missing 0.25] [--het 1] [--hwe 0] [--block-ld 0.9] [--block-ratio 0.9]
              [--tag-ld 0.8] [--min-block-bp 10] [--exe-sha256 SHA256] [--timeout-seconds 3600]
            Runs LDBlockShow 1.40. Defaults are D-prime and Gabriel blocks. Provide the original Linux bin directory
            containing LDBlockShow, ShowLDSVG and (for Gabriel) plink. The VCF contig must match the requested region.
            Emits result.svg and the genuine result.site.gz, result.TriangleV.gz and result.blocks.gz tables.
            Both measures also produce result.TriangleB.gz. At least three retained regional sites are needed.
            """;

    private LdBlockShowOriginal() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "--help", "-h").contains(args[0])) {
            out.print(HELP);
            return LdBlockShowNative.run(new String[]{"plot", "--help"}, out, err);
        }
        if ("plot".equals(args[0])) return LdBlockShowNative.run(args, out, err);
        if (!"plot-original".equals(args[0])) {
            err.println("FAIL2. Unknown operation. See ldblockshow --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("ldblockshow", args[0], options, out, err,
                    (work, manifest, warnings) -> plot(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ldblockshow plot-original --help.");
            return 2;
        }
    }

    private static void plot(Map<String,String> opt, Path work, Map<String,Object> manifest,
                             List<String> warnings) throws Exception {
        Path input = requiredFile(opt, "vcf");
        var region = REGION.matcher(FollowupSupport.required(opt, "region"));
        if (!region.matches() || Long.parseLong(region.group(2)) < 1 ||
                Long.parseLong(region.group(3)) < Long.parseLong(region.group(2)))
            throw new IllegalArgumentException("Supply a numeric, one-based --region CHR:START-END");
        String method = opt.getOrDefault("block-method", "gabriel");
        String block = switch (method) {
            case "gabriel" -> "1"; case "spine" -> "2"; case "cutoff" -> "3"; case "none" -> "5";
            default -> throw new IllegalArgumentException("Unknown --block-method " + method);
        };
        String measure = switch (opt.getOrDefault("measure", "dprime")) {
            case "dprime" -> "1"; case "r2" -> "2"; case "both" -> "3";
            default -> throw new IllegalArgumentException("Use --measure dprime, r2 or both");
        };
        Path bin = Path.of(FollowupSupport.required(opt, "runtime-dir")).toAbsolutePath().normalize();
        Path exe = bin.resolve("LDBlockShow");
        if (!Files.isExecutable(exe) || !Files.isReadable(bin.resolve("ShowLDSVG")) ||
                ("1".equals(block) && !Files.isExecutable(bin.resolve("plink"))))
            throw new VariantScoreAnalysis.Unavailable("Install the original LDBlockShow 1.40 bin directory, ShowLDSVG, Perl and PLINK for Gabriel blocks");
        String expected = opt.getOrDefault("exe-sha256", STOCK);
        String actual = FollowupSupport.hash(exe);
        if (!actual.equalsIgnoreCase(expected))
            throw new IllegalArgumentException("Runtime checksum mismatch. Use the 1.40 distribution or verify your source build and supply --exe-sha256");
        int timeout = FollowupSupport.integer(opt, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        Path samples = opt.containsKey("samples") ? requiredFile(opt, "samples") : null;
        validateHeader(input, samples);
        // Stock 1.40 passes path fragments to external utilities. Fixed aliases retain arbitrary caller filenames.
        String filename = input.getFileName().toString().toLowerCase(java.util.Locale.ROOT).endsWith(".gz") ? "input.vcf.gz" : "input.vcf";
        Path inputAlias = work.resolve(filename);
        Path rosterAlias = work.resolve("samples.txt");
        Path temporary = Files.createTempDirectory("omicsmatic-ldblockshow-").toAbsolutePath().normalize();
        Path runtimeAlias = temporary.resolve("runtime");
        try {
            if (!temporary.toString().matches("[A-Za-z0-9_./-]+"))
                throw new VariantScoreAnalysis.Unavailable("Use a Linux Java temporary directory with simple path characters for the original executable");
            Files.createSymbolicLink(runtimeAlias, bin);
            Files.createSymbolicLink(inputAlias, input);
            if (samples != null) Files.createSymbolicLink(rosterAlias, samples);
            String binary = runtimeAlias.resolve("LDBlockShow").toString();
            Path version = work.getParent().resolve("version.log");
            int probe = process(List.of(binary), work, version, Math.min(timeout, 30));
            if (probe != 1 || !Files.readString(version).contains("hewm2008 v1.40"))
                throw new IllegalArgumentException("Expected the original v1.40 help banner (no-argument exit 1)");
            List<String> command = new ArrayList<>(List.of(binary, "-InVCF", filename, "-OutPut", "result",
                    "-Region", region.group(), "-SeleVar", measure, "-BlockType", block));
            for (var item : Map.of("maf", "-MAF", "missing", "-Miss", "het", "-Het", "hwe", "-HWE", "tag-ld", "-TagSNPCut").entrySet())
                if (opt.containsKey(item.getKey())) command.addAll(List.of(item.getValue(), fraction(opt, item.getKey(), 0, item.getKey().equals("maf") ? 0.5 : 1)));
            if (opt.containsKey("block-ld") || opt.containsKey("block-ratio"))
                command.addAll(List.of("-BlockCut", fraction(opt, "block-ld", .2, 1) + ":" + fraction(opt, "block-ratio", .2, 1)));
            if (opt.containsKey("min-block-bp")) command.addAll(List.of("-SBMinLen",
                    Integer.toString(FollowupSupport.integer(opt, "min-block-bp", 10, 0, Integer.MAX_VALUE))));
            if (samples != null) command.addAll(List.of("-SubPop", "samples.txt"));
            manifest.put("source_version", "1.40");
            manifest.put("executable_sha256", actual);
            manifest.put("renderer_sha256", FollowupSupport.hash(bin.resolve("ShowLDSVG")));
            if (block.equals("1")) manifest.put("plink_sha256", FollowupSupport.hash(bin.resolve("plink")));
            manifest.put("vcf_sha256", FollowupSupport.hash(input));
            if (samples != null) manifest.put("sample_roster_sha256", FollowupSupport.hash(samples));
            manifest.put("original_arguments", List.copyOf(command.subList(1, command.size())));
            Path log = work.getParent().resolve("upstream.log");
            int status = process(command, work, log, timeout);
            String lines = Files.readString(log);
            lines.lines().filter(line -> line.startsWith("#Warning") || line.contains("-MAF reset")).forEach(warnings::add);
            if (status != 0) throw new IOException("LDBlockShow exited " + status + ". See upstream.log");
            if (lines.contains("can't be found in the SNP dataset") || lines.contains("LDBlocks should be with Region SNP Number"))
                throw new VariantScoreAnalysis.Unavailable("No LD map. Check the contig, regional boundaries and QC thresholds. Version 1.40 requires three retained variants");
            int sites = validateResults(work, measure, block, manifest);
            manifest.put("retained_sites", sites);
            manifest.put("pairs_per_measure", (long)sites * (sites - 1) / 2);
        } finally {
            Files.deleteIfExists(inputAlias); Files.deleteIfExists(rosterAlias);
            Files.deleteIfExists(runtimeAlias); Files.deleteIfExists(temporary);
        }
    }

    private static String fraction(Map<String,String> opt, String key, double min, double max) {
        double value = Double.parseDouble(opt.getOrDefault(key, "0.9"));
        if (!(value >= min && value <= max)) throw new IllegalArgumentException("--" + key + " outside [" + min + "," + max + "]");
        return Double.toString(value);
    }

    private static Path requiredFile(Map<String,String> opt, String key) throws VariantScoreAnalysis.Unavailable {
        Path path = Path.of(FollowupSupport.required(opt, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new VariantScoreAnalysis.Unavailable("Restore readable --" + key + " " + path);
        return path;
    }

    private static BufferedReader reader(Path file) throws IOException {
        var input = Files.newInputStream(file);
        try {
            var decoded = file.getFileName().toString().toLowerCase(java.util.Locale.ROOT).endsWith(".gz") ? new GZIPInputStream(input) : input;
            return new BufferedReader(new InputStreamReader(decoded, StandardCharsets.UTF_8));
        } catch (IOException ex) { input.close(); throw ex; }
    }

    private static void validateHeader(Path file, Path roster) throws IOException {
        try (var in = reader(file)) {
            String line;
            while ((line = in.readLine()) != null && line.startsWith("##")) { /* VCF metadata */ }
            if (line == null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                throw new IOException("Expected a VCF header with FORMAT and genotype samples");
            if (roster == null) return;
            var columns = Arrays.asList(line.split("\t", -1));
            var original = new HashSet<>(columns.subList(9, columns.size()));
            var seen = new HashSet<String>();
            for (String sample : Files.readAllLines(roster)) {
                if (!original.contains(sample) || !seen.add(sample))
                    throw new IOException("The sample roster contains an unknown or repeated VCF sample: " + sample);
            }
            if (seen.isEmpty()) throw new IOException("The sample roster is empty");
        }
    }

    private static int process(List<String> args, Path work, Path log, int timeout) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start the original 1.40 executable on this host. Supply a compatible Linux runtime");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Original command timed out; inspect the log or increase --timeout-seconds");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
        }
    }

    private static int validateResults(Path work, String measure, String block, Map<String,Object> manifest) throws IOException {
        Path site = work.resolve("result.site.gz");
        int count;
        try (var in = reader(site)) { count = Math.toIntExact(in.lines().count()); }
        if (count < 3) throw new IOException("Original executable published an incomplete site axis; inspect upstream.log");
        var products = new ArrayList<>(List.of("result.site.gz", "result.blocks.gz", "result.svg", "result.TriangleV.gz"));
        if (measure.equals("3")) products.add("result.TriangleB.gz");
        for (String name : products) {
            Path f = work.resolve(name);
            if (!Files.isRegularFile(f) || Files.size(f) == 0) throw new IOException("Missing original product " + name + "; inspect upstream.log and renderer dependencies");
            if (name.contains("Triangle")) {
                try (var in = reader(f)) {
                    String header = in.readLine();
                    if (header == null || !header.startsWith("#Region PairWise")) throw new IOException("Missing numerical matrix header: " + name);
                    for (int width = count - 1; width > 0; width--) {
                        String row = in.readLine();
                        if (row == null || row.split("\t", -1).length != width) throw new IOException("Truncated numerical matrix: " + name);
                    }
                    if (in.readLine() != null) throw new IOException("Extra rows in original triangular matrix: " + name);
                }
            } else if (name.endsWith(".svg")) {
                boolean end = false;
                try (var in = Files.newBufferedReader(f)) {
                    for (String row; (row = in.readLine()) != null;) if (row.contains("</svg>")) end = true;
                }
                if (!end) throw new IOException("Incomplete upstream SVG " + name);
            } else if (name.equals("result.blocks.gz") && block.equals("1")) {
                try (var in = reader(f)) {
                    String header = in.readLine();
                    if (header == null || !header.contains("NSNPS")) throw new IOException("PLINK did not complete its Gabriel blocks table; inspect upstream.log");
                }
            }
            manifest.put(name + "_sha256", FollowupSupport.hash(f));
        }
        return count;
    }
}
