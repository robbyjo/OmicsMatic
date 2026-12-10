/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Run the released dupRadar package on a duplicate-marked RNA-seq BAM. */
final class DupRadarOriginal {
    private DupRadarOriginal() {}
    private static final String SETUP = "Install the matched dupRadar/Rsubread release pair with tools/literature/dupradar/install_original.py, or supply --rscript PATH and --r-library DIR. See docs/literature/dupradar/ORIGINAL.md.";
    static final String HELP = """
        dupradar analyze-original --bam FILE --gtf FILE [--stranded 0|1|2 --paired true|false]
            [--threads N --fit --plot --version 1.44.0|1.36.0 --r-library DIR --rscript PATH]
            [--timeout-seconds N] --out NEW
          Input is duplicate-marked BAM and matching exon/gene_id GTF. Default is unstranded,
          single-end with one thread. Writes all original gene columns to rates.tsv and the
          runtime versions to runtime.tsv. --fit adds fit.tsv (logit and exp(logit) coefficients).
          --plot draws the original density.png, with its fitted model. Use a fresh output directory.
        """;
    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!op.equals("analyze-original")) throw new IllegalArgumentException("Unknown original dupRadar operation " + op);
            var regular = new ArrayList<String>();
            var switches = new LinkedHashSet<String>();
            for (String arg : args) {
                if (Set.of("--fit", "--plot").contains(arg)) {
                    if (!switches.add(arg)) throw new IllegalArgumentException("Duplicate option " + arg);
                } else regular.add(arg);
            }
            var opts = FollowupSupport.options(regular.toArray(String[]::new), Set.of("bam", "gtf", "stranded",
                    "paired", "threads", "version", "r-library", "rscript", "timeout-seconds", "out"));
            switches.forEach(key -> opts.put(key.substring(2), "true"));
            return VariantScoreAnalysis.execute("dupradar", op, opts, out, err,
                    (dir, manifest, warnings) -> execute(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }
    private static Path input(Map<String,String> opts, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " input. Supply a readable file");
        if (Files.size(p) == 0) throw new IOException("Empty --" + key + " input");
        return p;
    }
    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String version = opts.getOrDefault("version", "1.44.0");
        if (!Set.of("1.36.0", "1.44.0").contains(version)) throw new IllegalArgumentException("Choose --version 1.36.0 or 1.44.0");
        int strand = FollowupSupport.integer(opts, "stranded", 0, 0, 2);
        int threads = FollowupSupport.integer(opts, "threads", 1, 1, 64);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, 604800);
        String paired = opts.getOrDefault("paired", "false");
        if (!Set.of("true", "false").contains(paired)) throw new IllegalArgumentException("--paired must be true or false");
        Path bam = input(opts, "bam"), gtf = input(opts, "gtf");
        try (var stream = new GZIPInputStream(Files.newInputStream(bam))) {
            if (!Arrays.equals(stream.readNBytes(4), new byte[]{'B','A','M',1})) throw new IOException("Expected decompressed BAM magic");
        } catch (IOException e) { throw new IOException("Invalid BAM header. Supply a complete BAM file. " + e.getMessage()); }
        boolean exon = false;
        try (var reader = FollowupSupport.textReader(gtf)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] fields = line.split("\\t", -1);
                if (fields.length != 9) throw new IOException("GTF data lines must have nine tab-separated fields");
                if (fields[2].equals("exon") && fields[8].matches(".*(?:^|[;\\s])gene_id\\s+\"[^\"]+\".*")) { exon = true; break; }
            }
        }
        if (!exon) throw new IOException("GTF contains no exon features with a quoted gene_id. Supply the aligned assembly's gene annotation");
        String library = opts.getOrDefault("r-library", System.getenv().getOrDefault("DUPRADAR_R_LIBRARY", ""));
        if (!library.isEmpty()) {
            Path p = Path.of(library).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new VariantScoreAnalysis.Unavailable("Missing --r-library directory. " + SETUP);
            library = p.toString();
        }
        String rscript = FollowupSupport.executable(opts.getOrDefault("rscript", System.getenv().getOrDefault("DUPRADAR_RSCRIPT", "Rscript")));
        Path worker = dir.resolve("original.R").toAbsolutePath();
        try (var resource = DupRadarOriginal.class.getResourceAsStream("/org/jlinalg/cli/dupradar/original.R")) {
            if (resource == null) throw new IOException("Packaged dupRadar driver missing");
            Files.copy(resource, worker);
        }
        manifest.put("bam_sha256", FollowupSupport.hash(bam));
        manifest.put("gtf_sha256", FollowupSupport.hash(gtf));
        Path log = dir.resolve("original.log");
        var builder = new ProcessBuilder(rscript, "--vanilla", worker.toString(), version, library,
                bam.toString(), gtf.toString(), Integer.toString(strand), paired, Integer.toString(threads),
                opts.getOrDefault("fit", "false"), opts.getOrDefault("plot", "false"));
        builder.directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. " + SETUP); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("dupRadar exceeded its time limit. Check file size/resources or increase --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor(10, TimeUnit.SECONDS);
            }
        }
        Files.delete(worker);
        if (process.exitValue() != 0) {
            Path diagnostic = dir.resolve("error.txt");
            String detail = Files.isRegularFile(diagnostic) ? Files.readString(diagnostic).strip() :
                    "Rscript exited " + process.exitValue() + ". Check the BAM integrity, GTF annotation, and available memory";
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
            throw new IOException(detail);
        }
        var products = new ArrayList<>(List.of("rates.tsv","runtime.tsv"));
        if (opts.containsKey("fit")) products.add("fit.tsv");
        if (opts.containsKey("plot")) products.add("density.png");
        for (String name : products)
            if (!Files.isRegularFile(dir.resolve(name)) || Files.size(dir.resolve(name)) == 0)
                throw new IOException("Original dupRadar omitted requested product " + name);
        Path notes = dir.resolve("upstream-warnings.txt");
        if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
    }
}
