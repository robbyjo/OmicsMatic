/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDate;
import java.time.format.DateTimeParseException;
import java.util.ArrayDeque;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Look up metadata and retrieve cached annotation resources with the selected Bioconductor release. */
final class AnnotationHubOriginalCli {
    static final String HELP = """
            annotationhub query-original --cache DIR [--patterns FILE] [--species STRING]
              [--genome STRING] [--rdataclass STRING] --out NEW
            annotationhub fetch-original --cache DIR --id AH123 --out NEW
            Both accept [--snapshot YYYY-MM-DD] [--offline true|false] [--version 2.18.0|4.2.0]
              [--rscript PATH] [--r-library DIR] [--timeout-seconds 1800].
            The default is AnnotationHub 2.18.0 with network-enabled discovery. An online run can create
            or refresh the selected cache. Use a separate cache for each Bioconductor release.
            The patterns file has one original R case-insensitive regular expression per line, combined by AND.
            Exact species, genome and resource-class filters follow the query. Offline mode uses cached resources.
            Outputs: records.tsv and settings.tsv. Fetch also saves the original resource bytes (resource.sqlite for
            EnsDb, resource.bin otherwise) and checks their SHA-256. An EnsDb fetch dispatches the original [[id]].
            For setup, see docs/literature/annotationhub/ORIGINAL.md.
            """;
    private static final String SETUP = "Use a configured Rscript and matching Bioconductor library via --rscript "
            + "and --r-library. See tools/literature/annotationhub/runtime_install.py and docs/literature/annotationhub/ORIGINAL.md.";
    private static final Set<String> OPTIONS = Set.of("cache","patterns","species","genome","rdataclass","id",
            "snapshot","offline","version","rscript","r-library","timeout-seconds","out");

    private AnnotationHubOriginalCli() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h","--help","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!Set.of("query-original","fetch-original").contains(op)) throw new IllegalArgumentException("Unknown operation " + op);
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("annotationhub",op,options,out,err,
                    (work,manifest,warnings) -> execute(op,options,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See annotationhub --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> options, Path work,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        boolean fetch = op.equals("fetch-original");
        if (fetch) {
            if (!FollowupSupport.required(options,"id").matches("AH[1-9][0-9]*")) throw new IOException("Supply one AnnotationHub accession, e.g. --id AH78783");
            for (String key : List.of("patterns","species","genome","rdataclass"))
                if (options.containsKey(key)) throw new IOException("--" + key + " applies to query-original");
        } else if (options.containsKey("id")) throw new IOException("--id applies to fetch-original");
        String version = options.getOrDefault("version","2.18.0");
        if (!Set.of("2.18.0","4.2.0").contains(version)) throw new IOException("Choose --version 2.18.0 or 4.2.0");
        String snapshot = options.getOrDefault("snapshot","");
        if (options.containsKey("snapshot")) {
            try { LocalDate.parse(snapshot); }
            catch (DateTimeParseException e) { throw new IOException("Supply a valid --snapshot YYYY-MM-DD"); }
        }
        boolean offline = FollowupSupport.bool(options,"offline",false);
        Path cache = Path.of(FollowupSupport.required(options,"cache")).toAbsolutePath().normalize();
        if (Files.exists(cache) && !Files.isDirectory(cache)) throw new IOException("--cache must name a directory");
        if (offline && !Files.isRegularFile(cache.resolve("BiocFileCache.sqlite")))
            throw new VariantScoreAnalysis.Unavailable("Offline cache lacks BiocFileCache.sqlite. Populate it using an online run or restore the complete cache for this release");
        String patterns = "";
        if (options.containsKey("patterns")) {
            Path path = Path.of(options.get("patterns")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path)) throw new IOException("Missing patterns file " + path);
            if (Files.readAllLines(path).stream().noneMatch(s -> !s.isBlank())) throw new IOException("Supply at least one query pattern");
            manifest.put("patterns_sha256",FollowupSupport.hash(path));
            patterns = path.toString();
        }
        String lib = options.getOrDefault("r-library",System.getenv().getOrDefault("ANNOTATIONHUB_R_LIBRARY",""));
        if (!lib.isBlank()) {
            Path path = Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Missing requested R library. " + SETUP);
            lib = path.toString();
        }
        String rscript = FollowupSupport.executable(options.getOrDefault("rscript",System.getenv().getOrDefault("ANNOTATIONHUB_RSCRIPT","Rscript")));
        int timeout = FollowupSupport.integer(options,"timeout-seconds",1800,1,604800);
        manifest.put("requested_AnnotationHub",version);
        manifest.put("requested_offline",offline);
        manifest.put("cache",cache.toString());
        Path bridge = Files.createTempFile(work,".annotationhub-",".R");
        Path log = work.getParent().resolve("original.log");
        try {
            try (var in = AnnotationHubOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/annotationhub/original.R")) {
                if (in == null) throw new IOException("Missing original.R resource. Restore the application JAR");
                Files.copy(in,bridge,java.nio.file.StandardCopyOption.REPLACE_EXISTING);
            }
            List<String> command = List.of(rscript,"--vanilla",bridge.toString(),op,version,lib,cache.toString(),
                    Boolean.toString(offline),snapshot,patterns,options.getOrDefault("species",""),options.getOrDefault("genome",""),
                    options.getOrDefault("rdataclass",""),options.getOrDefault("id",""),work.toAbsolutePath().toString());
            Process process;
            try { process = new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Unable to start Rscript. " + SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("R lookup or retrieval timed out. Inspect original.log, check cache locks and network, or increase --timeout-seconds");
            } finally {
                if (process.isAlive()) {
                    OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                }
            }
            if (process.exitValue() != 0) {
                var tail = new ArrayDeque<String>();
                try (var lines = Files.lines(log)) {
                    lines.filter(s -> !s.isBlank()).forEach(s -> {
                        if (tail.size() == 6) tail.removeFirst();
                        tail.addLast(s.substring(0,Math.min(450,s.length())));
                    });
                }
                String detail = String.join(" ",tail) + ". Inspect original.log";
                if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
                throw new IOException(detail);
            }
            for (String required : List.of("records.tsv","settings.tsv"))
                if (!Files.isRegularFile(work.resolve(required)) || Files.size(work.resolve(required)) == 0)
                    throw new IOException("The original R run omitted " + required + ". Inspect original.log");
            if (fetch) {
                Path result = work.resolve("resource.sqlite");
                if (!Files.isRegularFile(result)) result = work.resolve("resource.bin");
                if (!Files.isRegularFile(result) || Files.size(result) == 0) throw new IOException("Resource retrieval produced no bytes. Repopulate the cache and retry");
                manifest.put("resource_file",result.getFileName().toString());
                manifest.put("resource_bytes",Files.size(result));
                manifest.put("resource_sha256",FollowupSupport.hash(result));
            }
            Path notes = work.resolve("source-warnings.txt");
            if (Files.exists(notes)) warnings.addAll(Files.readAllLines(notes));
        } finally {
            Files.deleteIfExists(bridge);
        }
    }
}
