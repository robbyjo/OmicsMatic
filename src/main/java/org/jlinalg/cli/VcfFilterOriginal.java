/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Run the original vcflib executable and its two optional P198 site-selection scripts. */
final class VcfFilterOriginal {
    private static final String BINARY_SHA = "df2cff88d0bddfc4b67ad3eb134451039598a293189bde8b4d42fd6a0cf73ed6";
    private static final String INFO_HEADER = "##INFO=<ID=";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final Pattern LEFT_OPERAND = Pattern.compile("(?:^|[(&|]\\s*)([A-Za-z_][A-Za-z0-9_.-]*)\\s+(?:[=<>!]|[+*/-])");
    private static final String HELP = """
            vcffilter filter-original --input FILE.vcf[.gz] (--filters EXPRESSIONS.txt | --expression TEXT) --out NEW
               (--runtime-dir DIR | --exe PATH) [--exe-sha256 HASH] [--site true|false]
               [--prefilter none|biallelic-snps] [--timeout-seconds N]
            Each nonblank filter line is one vcffilter -f expression, combined by AND. Use spaces around operators.
            --site true passes -s; the default lets vcflib remove failing ALT alleles. The optional biallelic-snps
            prefilter runs vcfsnps then vcfbiallelic. The original output is filtered.vcf, including header-only results.
            The qualified private vcflib 1.0.9 installation has bin/ and lib/. Supply an explicit SHA for another build.
            """;

    private VcfFilterOriginal() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return VcfFilterNative.run(new String[]{"filter","--help"}, out, err);
        }
        if (args[0].equals("filter")) return VcfFilterNative.run(args, out, err);
        if (!args[0].equals("filter-original")) {
            err.println("FAIL2. Unknown operation. See vcffilter --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                    "input", "filters", "expression", "out", "runtime-dir", "exe", "exe-sha256", "site", "prefilter", "timeout-seconds"));
            return VariantScoreAnalysis.execute("vcffilter", args[0], options, out, err,
                    (work, manifest, warnings) -> filter(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See vcffilter filter-original --help.");
            return 2;
        }
    }

    private static void filter(Map<String,String> o, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path vcf = readable(o, "input");
        List<String> expressions = expressions(o, manifest);
        String site = o.getOrDefault("site","false"), prefilter = o.getOrDefault("prefilter","none");
        if (!Set.of("true","false").contains(site)) throw new IOException("Choose --site true or false");
        if (!Set.of("none","biallelic-snps").contains(prefilter)) throw new IOException("Unknown --prefilter");
        int timeout = FollowupSupport.integer(o, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        if (o.containsKey("exe") && o.containsKey("runtime-dir")) throw new IOException("Choose a single --exe or --runtime-dir");
        if (!o.containsKey("exe") && !o.containsKey("runtime-dir"))
            throw new VariantScoreAnalysis.Unavailable("Supply the original --runtime-dir or --exe for vcflib vcffilter");
        Path dir = o.containsKey("runtime-dir") ? Path.of(o.get("runtime-dir")).toAbsolutePath().normalize() : null;
        Path exe = dir == null ? Path.of(o.get("exe")).toAbsolutePath().normalize() : dir.resolve("bin/vcffilter");
        executable(exe);
        String digest = FollowupSupport.hash(exe);
        String expected = o.getOrDefault("exe-sha256", BINARY_SHA);
        if (!digest.equalsIgnoreCase(expected)) throw new IOException("Executable SHA-256 differs. Restore the qualified executable or supply the independently verified --exe-sha256");
        manifest.put("executable_sha256", digest);
        manifest.put("executable_source", digest.equals(BINARY_SHA) ? "Ubuntu noble libvcflib-tools 1.0.9+dfsg1-3build1" : "User-supplied executable");
        manifest.put("filter_expressions", expressions);
        Path libs = dir == null ? null : dir.resolve("lib");
        if (libs != null && !Files.isDirectory(libs)) throw new VariantScoreAnalysis.Unavailable("Restore the private runtime library directory " + libs);
        if (libs != null && Files.isRegularFile(libs.resolve("libvcflib.so.2")))
            manifest.put("libvcflib_sha256", FollowupSupport.hash(libs.resolve("libvcflib.so.2")));
        Path log = work.getParent().resolve("upstream.log");
        var pipeline = new ArrayList<ProcessBuilder>();
        if (prefilter.equals("biallelic-snps")) {
            for (String name : List.of("vcfsnps","vcfbiallelic")) {
                Path script = exe.resolveSibling(name);
                executable(script);
                manifest.put(name + "_sha256", FollowupSupport.hash(script));
                pipeline.add(builder(List.of(script.toString()), libs, log));
            }
        }
        var command = new ArrayList<>(List.of(exe.toString()));
        if (site.equals("true")) command.add("-s");
        for (String expression : expressions) { command.add("-f"); command.add(expression); }
        pipeline.add(builder(command, libs, log));

        Path input = vcf;
        Path expanded = work.getParent().resolve("decompressed-input.vcf");
        try {
            if (vcf.toString().endsWith(".gz")) {
                try (InputStream raw = Files.newInputStream(vcf); InputStream stream = new GZIPInputStream(raw)) {
                    Files.copy(stream, expanded, StandardCopyOption.REPLACE_EXISTING);
                }
                input = expanded;
            }
            Set<String> fields = new HashSet<>();
            long inputCount = inspect(input,fields,expressions,warnings);
            for (String expression : expressions) {
                Matcher field = LEFT_OPERAND.matcher(expression);
                while (field.find()) {
                    String key = field.group(1);
                    if (!key.equals("QUAL") && !fields.contains(key))
                        warnings.add("Operand " + key + " has no INFO declaration. Inspect the original expression and VCF header.");
                }
            }
            Path output = work.resolve("filtered.vcf");
            pipeline.get(0).redirectInput(input.toFile());
            pipeline.get(pipeline.size()-1).redirectOutput(output.toFile());
            runPipeline(pipeline, timeout, log);
            long passed = inspect(output, new HashSet<>(),List.of(),warnings);
            manifest.put("input_records", inputCount);
            manifest.put("output_records", passed);
            if (passed == 0) warnings.add("The original program returned a header with zero passing VCF records.");
        } finally { Files.deleteIfExists(expanded); }
    }

    private static Path readable(Map<String,String> o, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new VariantScoreAnalysis.Unavailable("Restore readable --" + key + " file " + p);
        return p;
    }

    private static void executable(Path file) throws IOException {
        if (!Files.isRegularFile(file) || !Files.isExecutable(file))
            throw new VariantScoreAnalysis.Unavailable("Restore the executable " + file);
    }

    private static List<String> expressions(Map<String,String> o, Map<String,Object> manifest) throws IOException {
        if (o.containsKey("filters") == o.containsKey("expression")) throw new IOException("Choose exactly one --filters or --expression");
        List<String> values;
        if (o.containsKey("filters")) {
            Path p = readable(o, "filters");
            manifest.put("filters_sha256", FollowupSupport.hash(p));
            values = Files.readAllLines(p).stream().filter(line -> !line.isBlank()).toList();
        } else {
            values = List.of(o.get("expression"));
        }
        if (values.isEmpty() || values.stream().anyMatch(String::isBlank)) throw new IOException("Supply at least one nonblank filter expression");
        return values;
    }

    private static ProcessBuilder builder(List<String> args, Path libs, Path log) {
        ProcessBuilder builder = new ProcessBuilder(args).redirectError(ProcessBuilder.Redirect.appendTo(log.toFile()));
        if (libs != null) {
            String inherited = builder.environment().get("LD_LIBRARY_PATH");
            builder.environment().put("LD_LIBRARY_PATH", libs + (inherited == null || inherited.isEmpty() ? "" : ":" + inherited));
        }
        return builder;
    }

    private static void runPipeline(List<ProcessBuilder> builders, int timeout, Path log) throws Exception {
        List<Process> processes;
        try { processes = ProcessBuilder.startPipeline(builders); }
        catch (IOException ex) {throw new VariantScoreAnalysis.Unavailable("Cannot launch the original programs. Check executable permissions, dynamic libraries and Perl for the prefilter. " + ex.getMessage());}
        long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(timeout);
        try {
            for (int i = processes.size()-1; i >= 0; --i) {
                Process child = processes.get(i);
                if (!child.waitFor(Math.max(0,end-System.nanoTime()), TimeUnit.NANOSECONDS))
                    throw new IOException("Original vcflib pipeline timed out. See upstream.log or set --timeout-seconds");
                if (child.exitValue() != 0) {
                    String message;
                    try (var reader = Files.newBufferedReader(log)) { message = reader.readLine(); }
                    String detail = message == null ? "See upstream.log" : message;
                    if (child.exitValue() == 127 && detail.contains("shared libraries"))
                        throw new VariantScoreAnalysis.Unavailable("Restore the vcflib shared libraries. " + detail);
                    throw new IOException("Original " + Path.of(builders.get(i).command().get(0)).getFileName()
                            + " exited " + child.exitValue() + ". " + detail);
                }
            }
        } finally {
            for (Process child : processes) if (child.isAlive()) { child.descendants().forEach(ProcessHandle::destroyForcibly); child.destroyForcibly(); child.waitFor(); }
        }
    }

    private static long inspect(Path vcf, Set<String> fields, List<String> expressions, List<String> warnings) throws IOException {
        Map<String,Long> missing = new java.util.LinkedHashMap<>();
        Set<String> flags = new HashSet<>();
        long rows = 0;
        boolean columns = false;
        try (BufferedReader reader = Files.newBufferedReader(vcf)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith(INFO_HEADER) && !columns) {
                    int comma = line.indexOf(',', INFO_HEADER.length());
                    if (comma > 0) {
                        String key = line.substring(INFO_HEADER.length(),comma);
                        fields.add(key);
                        if (line.contains(",Type=Flag,")) flags.add(key);
                    }
                } else if (line.equals(COLUMNS) || line.startsWith(COLUMNS+"\t")) {
                    columns = true;
                    for (String expression : expressions) for (String token : expression.split("\\s+"))
                        if (fields.contains(token) && !flags.contains(token)) missing.putIfAbsent(token,0L);
                } else if (!line.startsWith("#") && !line.isEmpty()) {
                    if (!columns) throw new IOException("Missing required #CHROM VCF header before variant rows");
                    ++rows;
                    if (!missing.isEmpty()) {
                        String[] record = line.split("\t",9);
                        if (record.length < 8) throw new IOException("VCF record has fewer than eight columns at record " + rows);
                        String info = ";" + record[7] + ";";
                        for (var field : missing.entrySet()) {
                            String token = ";" + field.getKey() + "=";
                            int index = info.indexOf(token);
                            if (index < 0 || info.startsWith(".;", index + token.length()) || info.charAt(index + token.length()) == ';')
                                field.setValue(field.getValue() + 1);
                        }
                    }
                }
            }
        }
        if (!columns) throw new IOException("Missing required #CHROM VCF header");
        for (var field : missing.entrySet()) if (field.getValue() > 0)
            warnings.add("Input records lacking a value for INFO/" + field.getKey() + ": " + field.getValue()
                    + ". The original missing-value behavior was retained.");
        return rows;
    }
}
