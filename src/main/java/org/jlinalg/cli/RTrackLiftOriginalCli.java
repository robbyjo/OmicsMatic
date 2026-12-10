/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Calls the Bioconductor engine used by the liftOver workflow. */
final class RTrackLiftOriginalCli {
    static final String HELP = """
            liftover-r ranges-original --input FILE --chain FILE --out NEW
              [--exclude TEXT|none] [--edition 1.62.0|1.72.0] [--rscript PATH]
              [--r-library DIR] [--timeout-seconds N]
            Input TSV begins id, chrom, start, end, strand, followed by optional metadata.
            Use 1-based closed ranges, +, - or * strands and a local plain or gzip UCSC chain.
            Exclusion defaults to the literal "_" in either sequence name. "none" includes all.
            ranges.tsv contains every original mapped block in order; counts.tsv includes each input.
            Historical workflow liftOver 1.26.0 uses rtracklayer; this adapter defaults to the
            Bioconductor 3.18 engine 1.62.0. See docs/literature/rtracklayer-liftover/ORIGINAL.md.
            """;
    private static final String SETUP = "Run tools/literature/rtracklayer_liftover/runtime_install.py, "
            + "or specify --rscript and --r-library with the selected rtracklayer edition.";
    private RTrackLiftOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "chain", "exclude", "edition", "out",
                    "rscript", "r-library", "timeout-seconds"));
            return VariantScoreAnalysis.execute("liftover-r", "ranges-original", opts, out, err,
                    (work, manifest, warnings) -> execute(opts, work, manifest, warnings));
        } catch (RuntimeException e) {
            err.println("FAIL2. " + e.getMessage() + ". See liftover-r ranges-original --help.");
            return 2;
        }
    }

    private static Path input(Map<String,String> opts, String key, Map<String,Object> manifest) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Missing --" + key + " file " + path);
        manifest.put(key + "_sha256", FollowupSupport.hash(path));
        return path;
    }

    static Path plainChain(Path chain, Path stage) throws IOException {
        try (var raw = Files.newInputStream(chain); var stream = new java.io.BufferedInputStream(raw)) {
            stream.mark(2);
            if (stream.read() != 0x1f || stream.read() != 0x8b) return chain;
            stream.reset();
            Path copy = stage.resolve("input.chain");
            try (var gzip = new GZIPInputStream(stream)) {
                Files.copy(gzip, copy);
            }
            return copy;
        }
    }

    private static void execute(Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path ranges = input(opts, "input", manifest);
        Path chain = input(opts, "chain", manifest);
        String edition = opts.getOrDefault("edition", "1.62.0");
        if (!Set.of("1.62.0", "1.72.0").contains(edition))
            throw new IOException("Use --edition 1.62.0 or 1.72.0");
        String exclude = opts.getOrDefault("exclude", "_");
        if (exclude.isEmpty() || exclude.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use a nonempty literal exclusion text or --exclude none");
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 14400, 1, 604800);
        String r = FollowupSupport.executable(opts.getOrDefault("rscript",
                System.getenv().getOrDefault("LIFTOVER_R_RSCRIPT", "Rscript")));
        Path scratch = Files.createTempDirectory(work, ".rtracklayer-");
        Path log = work.getParent().resolve("original.log");
        try {
            Path driver = scratch.resolve("original.R");
            try (var resource = RTrackLiftOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/liftover-r/original.R")) {
                if (resource == null) throw new IOException("Missing packaged R driver. Restore the application JAR");
                Files.copy(resource, driver);
            }
            var pb = new ProcessBuilder(r, "--vanilla", driver.toString(), edition, ranges.toString(),
                    plainChain(chain, scratch).toString(), exclude, work.toAbsolutePath().toString());
            pb.directory(scratch.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            String library = opts.getOrDefault("r-library", System.getenv("LIFTOVER_R_LIBRARY"));
            if (library != null) {
                Path lib = Path.of(library).toAbsolutePath().normalize();
                if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Missing R library directory. " + SETUP);
                pb.environment().put("R_LIBS_USER", lib.toString());
            }
            manifest.put("workflow_version", "1.26.0");
            manifest.put("requested_rtracklayer", edition);
            manifest.put("exclude", exclude);
            Process proc;
            try { proc = pb.start(); }
            catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Could not start Rscript. " + SETUP); }
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("rtracklayer timed out. Inspect original.log or increase --timeout-seconds");
            } finally {
                if (proc.isAlive()) {
                    OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                    proc.destroyForcibly();
                }
            }
            if (proc.exitValue() != 0) {
                String detail;
                try (var lines = Files.lines(log)) {
                    detail = lines.filter(s -> s.startsWith("rtracklayer: ")).reduce((a,b) -> b)
                            .orElse("Original R process exited " + proc.exitValue());
                }
                if (proc.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
                throw new IOException(detail + ". Inspect original.log, the range fields and the input chain");
            }
            for (String name : List.of("ranges.tsv", "counts.tsv", "settings.tsv"))
                if (!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name)) == 0)
                    throw new IOException("Missing original output " + name);
            if (Files.isRegularFile(work.resolve("source-warnings.txt")))
                warnings.addAll(Files.readAllLines(work.resolve("source-warnings.txt")));
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
}
