/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.concurrent.TimeUnit;

/** Single-sample PacBio structural variant calling with study releases. */
public final class PbsvCli {
    private PbsvCli() {}

    private static final String HELP = """
            pbsv call --bam SAMPLE.bam --reference REF.fa --reads hifi|clr
              --expected-version 2.8.0|2.9.0|2.11.0 --executable /path/to/pbsv --out NEW
              [--bam-index FILE] [--fai FILE] [--tandem-repeats FILE.bed] [--timeout SECONDS]
              Supply the original Linux release, a coordinate-sorted, single-sample PacBio BAM
              with .bam.bai or .bam.csi and uncompressed FASTA with .fai.
              Timeout applies per command (default 86400 seconds).
              SKIP3 restore inputs or software. FAIL2 check options, files and log.
              NO_RESULT means no variant records. Inspect WARNINGS.md and analysis-status.json.
              See docs/literature/pbsv.md for installation and supported layouts.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && "call".equals(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!args[0].equals("call")) throw new IllegalArgumentException("Expected pbsv call");
            String tool = "pbsv";
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                    "bam", "reference", "bam-index", "fai", "reads", "tandem-repeats", "expected-version",
                    "executable", "out", "timeout"));
            FollowupSupport.externalTransaction(options, "pbsv " + args[0], (root, manifest) -> {
                String status;
                manifest.put("required_tool", tool);
                Path dir = Files.createDirectory(root.resolve("run"));
                try {
                    long count = call(options, root, dir, manifest, warnings);
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0)
                        warnings.add("NO_RESULT. No variants reported. Review coverage, input and logs before interpreting the empty VCF.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Install or configure " + tool + " and check file paths. " :
                            "FAIL2. Check the " + tool + " version, input layout and options. ") + message(ex) +
                            ". See pbsv --help and retry in a new directory.");
                }
                if (code[0] == 0)
                    for (String name : List.of("calls.vcf", "reads.svsig.gz", "variants.tsv", "summary.tsv"))
                        Files.move(dir.resolve(name), root.resolve(name));
                FollowupSupport.removeTree(dir);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# pbsv — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. " + message(ex) + ". See pbsv --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during analysis");
    }

    private static final Map<String,String> RELEASES = Map.of(
            "2.8.0", "d9f97b72c3d923fbcc4c882d79a998929ca70338955651ba6aed396ebb93b052",
            "2.9.0", "3daf41d28f5d0063f68c49ce790ab17b648f1d2459122f5c13704598342db97c",
            "2.11.0", "01d83ec77ce40a5416b2a591f98090c51870b25d66650eccc7d7c493e1da5ae6");

    private static AnalysisFileSupport.Pin pin(Path p) throws IOException {
        return AnalysisFileSupport.Pin.read(p.toAbsolutePath().normalize());
    }

    private static long call(Map<String,String> o, Path root, Path dir, Map<String,Object> manifest,
                             List<String> warnings) throws IOException, InterruptedException {
        String version = FollowupSupport.required(o, "expected-version");
        if (!RELEASES.containsKey(version)) throw new IOException("Use 2.8.0, 2.9.0 or 2.11.0");
        String type = FollowupSupport.required(o, "reads");
        if (!Set.of("hifi", "clr").contains(type)) throw new IOException("--reads must be hifi or clr");
        int timeout = FollowupSupport.integer(o, "timeout", 86400, 1, Integer.MAX_VALUE);
        var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        var hashes = new LinkedHashMap<String,String>();
        manifest.put("source_sha256", hashes);
        Path bam = Path.of(FollowupSupport.required(o, "bam")).toAbsolutePath().normalize();
        Path ref = Path.of(FollowupSupport.required(o, "reference")).toAbsolutePath().normalize();
        String defaultIndex = !Files.exists(Path.of(bam + ".bai")) && Files.exists(Path.of(bam + ".csi"))
                ? bam + ".csi" : bam + ".bai";
        Path index = Path.of(o.getOrDefault("bam-index", defaultIndex));
        Path fai = Path.of(o.getOrDefault("fai", ref + ".fai"));
        Path bed = o.containsKey("tandem-repeats") ? Path.of(FollowupSupport.required(o,"tandem-repeats")) : null;
        String ix = index.toString().endsWith(".csi") ? "reads.bam.csi" : "reads.bam.bai";
        if (!o.containsKey("executable"))
            throw new VariantScoreAnalysis.Unavailable("Supply --executable for release " + version);
        var exe = AnalysisFileSupport.input(o, "executable");
        hashes.put("pbsv", exe.sha256());
        if (!Files.isExecutable(exe.path()))
            throw new VariantScoreAnalysis.Unavailable("Check execute permissions on " + exe.path());
        if (!RELEASES.get(version).equals(exe.sha256()))
            throw new IOException("Release digest mismatch. Use the GitHub pbsv asset for v" + version);
        String program = exe.path().toString();
        execute(List.of(program, "--version"), dir, root.resolve("version.log"), Math.min(timeout, 30), true);
        String banner = Files.readString(root.resolve("version.log")).strip();
        if (!banner.startsWith("pbsv " + version + " (commit ") || banner.contains("\n"))
            throw new IOException("Expected pbsv " + version + ". Check version.log");
        manifest.put("pbsv_version", banner);
        pins.put("reads.bam", pin(bam));
        pins.put(ix, pin(index));
        pins.put("reference.fa", pin(ref));
        pins.put("reference.fa.fai", pin(fai));
        if (bed != null) pins.put("repeats.bed", pin(bed));
        for (var entry : pins.entrySet()) {
            hashes.put(entry.getKey(), entry.getValue().sha256());
            Files.createSymbolicLink(dir.resolve(entry.getKey()), entry.getValue().path());
        }
        String sample = PbsvInput.validate(bam, index, ref, fai, bed);
        manifest.put("sample", sample);
        if (bed == null)
            warnings.add("WARNING. No tandem-repeat intervals supplied. Review repeat-associated calls with care.");
        var discover = new ArrayList<>(List.of(program, "discover"));
        var call = new ArrayList<>(List.of(program, "call"));
        if (type.equals("hifi")) {
            discover.add("--hifi");
            call.add("--hifi");
        }
        if (bed != null) discover.addAll(List.of("--tandem-repeats", "repeats.bed"));
        discover.addAll(List.of("reads.bam", "reads.svsig.gz"));
        call.addAll(List.of("-j", "1", "reference.fa", "reads.svsig.gz", "calls.vcf"));
        manifest.put("discover_arguments", discover.subList(1, discover.size()));
        manifest.put("call_arguments", call.subList(1, call.size()));
        execute(discover, dir, root.resolve("discover.log"), timeout, false);
        long signatures = checkSignatures(dir.resolve("reads.svsig.gz"), sample, banner);
        verify(exe);
        execute(call, dir, root.resolve("call.log"), timeout, false);
        Path vcf = dir.resolve("calls.vcf");
        checkSource(vcf, banner);
        long count = PbsvResults.audit(vcf, fai, sample, dir.resolve("variants.tsv"));
        if (signatures == 0 && count > 0) throw new IOException("Calls reported without signature data");
        for (var input : pins.values()) verify(input);
        verify(exe);
        manifest.put("signature_rows", signatures);
        manifest.put("vcf_records", count);
        Files.writeString(dir.resolve("summary.tsv"), "version\treads\tsample\tsignature_rows\tvcf_records\n"
                + version + "\t" + type + "\t" + sample + "\t" + signatures + "\t" + count + "\n");
        return count;
    }

    static long checkSignatures(Path file, String sample, String banner) throws IOException {
        boolean version = false, identity = false, contig = false;
        long n = 0;
        try (var in = new BufferedReader(new InputStreamReader(
                new GZIPInputStream(Files.newInputStream(file)), java.nio.charset.StandardCharsets.UTF_8))) {
            if (!"#SVSIG\t1.7.0".equals(in.readLine())) throw new IOException("Unexpected SVSIG header");
            for (String s; (s = in.readLine()) != null;) {
                if (s.startsWith("#PBSV_VERSION\t")) {
                    if (version || !s.equals("#PBSV_VERSION\t" + banner.substring(5)))
                        throw new IOException("Unexpected SVSIG release");
                    version = true;
                } else if (s.startsWith("#BIO_SAMPLE_NAMES\t")) {
                    if (identity || !s.equals("#BIO_SAMPLE_NAMES\t" + sample + "\t0"))
                        throw new IOException("SVSIG sample does not match BAM");
                    identity = true;
                } else if (s.startsWith("#CONTIG_LENGTH\t")) {
                    contig = true;
                } else if (!s.startsWith("#")) {
                    if (!version || !identity || !contig || s.indexOf('\t') < 1)
                        throw new IOException("Malformed SVSIG data");
                    n++;
                }
            }
        }
        if (!version || !identity || !contig) throw new IOException("Incomplete SVSIG header");
        return n;
    }

    static void checkSource(Path file, String banner) throws IOException {
        try (var header = Files.newBufferedReader(file)) {
            for (String line; (line = header.readLine()) != null && line.startsWith("##");)
                if (line.equals("##source=" + banner)) return;
        }
        throw new IOException("VCF source does not match the selected release");
    }

    private static void execute(List<String> cmd, Path dir, Path log,
                                int seconds, boolean prerequisite) throws IOException, InterruptedException {
        var builder = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("LC_ALL","C");
        Process p;
        try {
            p = builder.start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot execute " + cmd.get(0) + ". Check installation and permissions");
        }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(seconds, TimeUnit.SECONDS))
                throw new IOException("Timeout. Check " + log.getFileName() + " and --timeout");
            if (p.exitValue() != 0) {
                String msg = "Exit " + p.exitValue() + ". Inspect " + log.getFileName();
                if (prerequisite) throw new VariantScoreAnalysis.Unavailable("Cannot run prerequisite. " + msg);
                throw new IOException(msg);
            }
        } finally {
            if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
            }
        }
    }
}
