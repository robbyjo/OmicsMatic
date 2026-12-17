/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Paired human single-cell archive imports for R046. */
public final class AtlasFastqCli {
    private AtlasFastqCli() {}

    private static final String HELP = """
            atlas-fastq bam --input original.bam --executable PATH_TO_BAMTOFASTQ --out NEW
            atlas-fastq sra --input paired.sra --executable PATH_TO_FASTQ_DUMP --out NEW
              Use bamtofastq 1.3.2 for a local 10x GEX BAM, or fastq-dump 2.11.0
              for a local SRA containing both mates, including the barcode read.
              --r1-bases N checks the entire first read length (barcode and UMI).
              --timeout SECONDS limits conversion time (default 86400).
              See docs/literature/atlas-fastq.md for the supported layouts.
              SKIP3 restore the input or install/configure the named program.
              FAIL2 fix the command, version, data or destination. NO_RESULT means zero pairs.
              Inspect WARNINGS.md and analysis-status.json before using any files.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && Set.of("bam", "sra").contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean bam = switch (args[0]) {
                case "bam" -> true;
                case "sra" -> false;
                default -> throw new IllegalArgumentException("Choose bam or sra");
            };
            String tool = bam ? "bamtofastq 1.3.2" : "fastq-dump 2.11.0";
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "executable", "r1-bases", "timeout"));
            FollowupSupport.externalTransaction(options, "atlas-fastq " + args[0], (root, manifest) -> {
                String status;
                manifest.put("required_tool", tool);
                Path pending = Files.createDirectory(root.resolve("pending"));
                try {
                    int width = options.containsKey("r1-bases")
                            ? FollowupSupport.integer(options, "r1-bases", 0, 1, Integer.MAX_VALUE) : 0;
                    int seconds = FollowupSupport.integer(options, "timeout", 86400, 1, Integer.MAX_VALUE);
                    var input = AnalysisFileSupport.input(options, "input");
                    if (!options.containsKey("executable"))
                        throw new VariantScoreAnalysis.Unavailable("Supply --executable with the path to " + tool);
                    var exe = AnalysisFileSupport.input(options, "executable");
                    if (!Files.isExecutable(exe.path()))
                        throw new VariantScoreAnalysis.Unavailable("Choose an executable file for " + tool);
                    checkVersion(bam, exe.path(), root, seconds);
                    long count = convert(bam, input.path(), exe.path(), pending, width, seconds, warnings);
                    verify(input);
                    verify(exe);
                    manifest.put("pairs", count);
                    manifest.put("checked_r1_bases", width == 0 ? "unspecified" : width);
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0)
                        warnings.add("NO_RESULT. No pairs found. Verify the archive and read layout. No FASTQs published.");
                    else {
                        Files.writeString(pending.resolve("summary.tsv"), "mode\ttool\tpairs\n"
                                + args[0] + "\t" + tool + "\t" + count + "\n");
                        if (width == 0)
                            warnings.add("WARNING. R1 width was not specified. Check files.tsv against the study design"
                                    + " or rerun with --r1-bases.");
                        if (!bam)
                            warnings.add("WARNING. Pairing cannot establish barcode identity. Confirm that the original"
                                    + " SRA retained the barcode read. Otherwise use the submitted 10x BAM.");
                    }
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Install or configure " + tool + " and check both file paths. " :
                            "FAIL2. Check the " + tool + " version, input layout and options. ") + message(ex) +
                            ". See atlas-fastq --help and retry in a new directory.");
                }
                if (status.equals("completed")) {
                    try (var files = Files.list(pending)) {
                        for (Path path : files.toList()) Files.move(path, root.resolve(path.getFileName()));
                    }
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# ATLAS-FASTQ — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. " + message(ex) + ". See atlas-fastq --help and retry in a new directory.");
            return 2;
        }
    }

    private static void checkVersion(boolean bam, Path exe, Path root, int seconds) throws Exception {
        Path log = root.resolve("version.log");
        int rc = AnalysisFileSupport.process(List.of(exe.toString(), bam ? "--help" : "--version"),
                log, root, Math.min(seconds, 60));
        String text = Files.readString(log);
        if (!bam && (rc == 78 || text.contains("has not been configured")))
            throw new VariantScoreAnalysis.Unavailable("Configure SRA Toolkit using vdb-config or supply its bundled"
                    + " fastq-dump-orig.2.11.0 for local files");
        var pattern = Pattern.compile(bam ? "(?m)^bamtofastq v1\\.3\\.2\\s*$"
                : "(?m)^(?:.*[/\\\\])?fastq-dump(?:-orig)?(?:\\.2(?:\\.11\\.0)?)?(?:\\.exe)?\\s*:\\s*2\\.11\\.0\\s*$");
        boolean launcher = !bam && (exe.getFileName().toString().equals("fastq-dump")
                || exe.getFileName().toString().equals("fastq-dump.exe"))
                && text.strip().equals("\"" + exe + "\" version 2.11.0");
        if (rc != 0 || !(launcher || pattern.matcher(text).find()))
            throw new IOException("Unexpected program or release. Inspect version.log");
    }

    private static long convert(boolean bam, Path input, Path exe, Path pending, int width, int seconds,
                                List<String> warnings) throws Exception {
        long expected = -1;
        if (bam) {
            expected = AtlasBamInput.check(input, width);
            if (expected == 0) return 0;
        } else {
            try (var stream = Files.newInputStream(input)) {
                if (!Arrays.equals(stream.readNBytes(8), "NCBI.sra".getBytes(java.nio.charset.StandardCharsets.US_ASCII)))
                    throw new IOException("Supply a local unencrypted SRA archive");
            }
        }
        Path fastq = pending.resolve("fastq");
        Path log = pending.getParent().resolve("conversion.log");
        var cmd = bam
                ? List.of(exe.toString(), "--nthreads=1", input.toString(), fastq.toString())
                : List.of(exe.toString(), "--split-files", "--gzip", "--outdir", fastq.toString(), input.toString());
        int rc = AnalysisFileSupport.process(cmd, log, pending, seconds);
        if (rc != 0) {
            if (!bam && rc == 78)
                throw new VariantScoreAnalysis.Unavailable("Configure SRA Toolkit using vdb-config");
            throw new IOException("Conversion exited with code " + rc + ". Inspect conversion.log");
        }
        long written = -1, observed = -1;
        try (var lines = Files.newBufferedReader(log)) {
            boolean warn = false;
            for (String line; (line = lines.readLine()) != null;) {
                var match = (bam ? BAM_TOTAL : SRA_TOTAL).matcher(line);
                if (match.find()) {
                    long n = Long.parseLong(match.group(1).replace(",", ""));
                    if (bam) {
                        observed = n;
                        written = Long.parseLong(match.group(2).replace(",", ""));
                    } else if (line.startsWith("Read ")) observed = n;
                    else written = n;
                }
                String lower = line.toLowerCase(Locale.ROOT);
                if (lower.contains("warning") || lower.contains("skipping")) warn = true;
            }
            if (warn) warnings.add("WARNING. The converter reported a warning. Inspect conversion.log.");
        }
        if (written < 0 || observed != written || (bam && written != expected))
            throw new IOException("Unconfirmed or inconsistent counts. Check conversion.log and the archive layout");
        if (!Files.isDirectory(fastq, LinkOption.NOFOLLOW_LINKS)) {
            if (written == 0 && !Files.exists(fastq, LinkOption.NOFOLLOW_LINKS)) return 0;
            throw new IOException("Converter did not create the expected directory. Check conversion.log");
        }
        long pairs = AtlasFastqFiles.audit(fastq, bam, width, pending.resolve("files.tsv"));
        if (pairs != written)
            throw new IOException("Paired output count differs from the reported total. Check conversion.log");
        return pairs;
    }

    private static final Pattern BAM_TOTAL = Pattern.compile("Observed ([0-9,]+) read pairs\\. Wrote ([0-9,]+) read pairs");
    private static final Pattern SRA_TOTAL = Pattern.compile("^(?:Read|Written) ([0-9,]+) spots? for ");

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during analysis");
    }

}
