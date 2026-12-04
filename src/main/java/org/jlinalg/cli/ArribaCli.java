/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.*;

/** Runs the original versioned Arriba caller on STAR-aligned human tumor RNA-seq. */
final class ArribaCli {
    private static final List<String> FILES = List.of("bam", "chimeric", "assembly", "gtf", "blacklist",
            "known-fusions", "tags", "protein-domains");
    private static final Map<String,String> SWITCHES = Map.of("bam", "-x", "chimeric", "-c", "assembly", "-a",
            "gtf", "-g", "blacklist", "-b", "known-fusions", "-k", "tags", "-t", "protein-domains", "-p");
    private static final List<String> FLAGS = List.of("fusion-transcript", "peptide-sequence", "read-identifiers", "discarded-details");
    private static final Pattern VERSION = Pattern.compile("(?m)^Version:\\s*([^\\s]+)\\s*$");
    private static final Pattern DIAGNOSTIC = Pattern.compile("(?i)(?:\\b(?:warning|error|fatal)\\s*[:!]|\\[[WE]::)");
    private static final List<String> SUPPORT = List.of("split_reads1", "split_reads2", "discordant_mates");
    private static final String HEADER_START = "#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\t"
            + "breakpoint1\tbreakpoint2\tsite1\tsite2\ttype\t";
    private static final String EVIDENCE = "split_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\tconfidence\t";
    private static final String HEADER_120 = HEADER_START + "direction1\tdirection2\t" + EVIDENCE
            + "closest_genomic_breakpoint1\tclosest_genomic_breakpoint2\tfilters\tfusion_transcript\treading_frame\tpeptide_sequence\tread_identifiers";
    private static final String HEADER_230 = HEADER_START + EVIDENCE + "reading_frame\ttags\tretained_protein_domains\t"
            + "closest_genomic_breakpoint1\tclosest_genomic_breakpoint2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\t"
            + "direction1\tdirection2\tfilters\tfusion_transcript\tpeptide_sequence\tread_identifiers";
    private static final Set<String> EDITIONS = Set.of("1.2.0", "2.3.0");

    static int run(String[] argv, PrintStream out, PrintStream err) {
        if (argv.length == 0 || Arrays.asList(argv).contains("--help")) {
            out.println("""
                arriba-call --version 1.2.0|2.3.0 --bam STAR.bam --assembly genome.fa --gtf genes.gtf
                    --blacklist blacklist.tsv.gz --out NEW_DIR [--chimeric Chimeric.out.sam]
                    [--known-fusions FILE] [--strandedness auto|yes|no|reverse] [--disable-filters NAMES]
                    [--executable FILE]
                Arriba 1.2.0 accepts --fusion-transcript, --peptide-sequence and --read-identifiers.
                Arriba 2.3.0 accepts --tags FILE, --protein-domains FILE and --discarded-details.
                Supply --chimeric for STAR SeparateSAMold. STAR WithinBAM needs only --bam.
                Supply human reference files matching the alignments. The original enabled blacklist
                filter requires its database. An explicit --disable-filters blacklist disables it.
                Results are the original results/fusions.tsv and results/fusions.discarded.tsv.
                Inspect WARNINGS.md for actions on a runtime skip (exit 3) or failure (exit 2).
                """);
            return 0;
        }
        try {
            var allowed = new LinkedHashSet<>(FILES);
            allowed.addAll(FLAGS);
            allowed.addAll(Set.of("out", "version", "executable", "disable-filters", "strandedness"));
            var arguments = new ArrayList<String>();
            for (String arg : argv) {
                arguments.add(arg);
                if (arg.startsWith("--") && FLAGS.contains(arg.substring(2))) arguments.add("true");
            }
            var opts = options(arguments.toArray(String[]::new), allowed);
            int[] status = {0};
            externalTransaction(opts, "arriba-call", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    status[0] = call(opts, dir, work, manifest, err);
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    status[0] = problem(dir, manifest, err, 2, e.getMessage() == null ? e.toString() : e.getMessage());
                } finally {
                    PredictDbTraining.remove(work);
                }
            });
            if (status[0] == 0) out.println("Wrote Arriba fusion reports to " + opts.get("out") + "/results");
            return status[0];
        } catch (Exception e) {
            err.println("ERROR. " + e.getMessage());
            return 2;
        }
    }

    private static int call(Map<String,String> opts, Path dir, Path work,
                            Map<String,Object> manifest, PrintStream err) throws Exception {
        String version = required(opts, "version");
        if (!EDITIONS.contains(version)) throw new IOException("Select the original Arriba release with --version 1.2.0 or 2.3.0.");
        var inputs = new LinkedHashMap<String,Path>();
        for (String key : FILES) {
            if (opts.containsKey(key) || Set.of("bam", "assembly", "gtf").contains(key))
                inputs.put(key, CommotCli.inputFile(opts, key));
        }
        Path results = Files.createDirectory(work.resolve("results"));
        List<String> args = callerArguments(opts, inputs, results);
        String setup = "Install the matching Linux release from https://github.com/suhrig/arriba/releases/tag/v" + version
                + " and select its original binary with --executable FILE. Rerun in a new directory.";
        Path executable = selectExecutable(opts, version);
        manifest.put("requested_version", version);
        if (executable == null)
            return problem(dir, manifest, err, 3, "Arriba " + version + " is unavailable. " + setup);
        var hashes = new LinkedHashMap<Path,String>();
        var named = new LinkedHashMap<String,String>();
        for (var entry : inputs.entrySet()) {
            String digest = hash(entry.getValue());
            named.put(entry.getKey(), digest);
            hashes.put(entry.getValue(), digest);
        }
        if (inputs.get("bam").toString().toLowerCase(Locale.ROOT).endsWith(".cram")
                || opts.getOrDefault("chimeric","").toLowerCase(Locale.ROOT).endsWith(".cram")) {
            Path assembly = inputs.get("assembly");
            for (String suffix : List.of(".fai", ".gzi")) {
                Path index = Path.of(assembly + suffix);
                if (!Files.isRegularFile(index)) {
                    if (suffix.equals(".fai")) throw new IOException("Build the FASTA index with samtools faidx for CRAM input: " + index);
                    continue;
                }
                String digest = hash(index);
                named.put("assembly" + suffix, digest);
                hashes.put(index, digest);
            }
        }
        String binaryHash = hash(executable);
        hashes.put(executable, binaryHash);
        manifest.put("analysis_inputs_sha256", named);
        manifest.put("executable_path", executable.toString());
        manifest.put("executable_sha256", binaryHash);
        Path help = dir.resolve("arriba-version.log");
        int probe;
        try {
            probe = execute(List.of(executable.toString(), "-h"), work, help);
        } catch (IOException e) {
            return problem(dir, manifest, err, 3, "Could not start Arriba. " + e.getMessage() + ". " + setup);
        }
        var match = VERSION.matcher(Files.readString(help));
        String detected = match.find() ? match.group(1) : "unrecognized";
        manifest.put("detected_version", detected);
        if (probe != 0 || !version.equals(detected))
            return problem(dir, manifest, err, 3, "Requested Arriba " + version + ", detected " + detected
                    + " (version probe exit " + probe + "). Inspect arriba-version.log. " + setup);
        Path log = dir.resolve("arriba.log");
        var command = new ArrayList<>(List.of(executable.toString()));
        command.addAll(args);
        manifest.put("upstream_arguments", args);
        int exit = execute(command, work, log);
        manifest.put("upstream_exit_code", exit);
        var notices = diagnostics(log);
        if (exit != 0) {
            String detail = notices.isEmpty() ? "Inspect arriba.log for the caller's diagnostic." : String.join("\n", notices);
            return problem(dir, manifest, err, 2, "Arriba exited " + exit + ". " + detail
                    + "\nCheck STAR chimeric output mode, the human reference build and the selected release's databases.");
        }
        long passing = reportRows(results.resolve("fusions.tsv"), version);
        long discarded = reportRows(results.resolve("fusions.discarded.tsv"), version);
        RegenieRuntime.verify(hashes);
        manifest.put("passing_fusions", passing);
        manifest.put("discarded_fusions", discarded);
        boolean blacklistOff = filterNames(opts.getOrDefault("disable-filters", "")).contains("blacklist");
        if (blacklistOff) notices.add("Blacklist filtering was explicitly disabled. Supply --blacklist with a matching human blacklist to enable it.");
        if (!notices.isEmpty()) {
            String warning = "# Arriba warnings\n\n" + String.join("\n", notices) + "\nSee arriba.log for context.\n";
            Files.writeString(dir.resolve("WARNINGS.md"), warning);
            err.print(warning);
        }
        Files.move(results, dir.resolve("results"));
        manifest.put("analysis_status", notices.isEmpty() ? "completed" : "completed-with-warnings");
        return 0;
    }

    static List<String> callerArguments(Map<String,String> opts, Map<String,Path> inputs, Path results) throws IOException {
        String version = required(opts, "version");
        boolean old = version.equals("1.2.0");
        for (String incompatible : old ? List.of("tags", "protein-domains", "discarded-details")
                : List.of("fusion-transcript", "peptide-sequence", "read-identifiers")) {
            if (opts.containsKey(incompatible)) throw new IOException("--" + incompatible + " is unavailable in Arriba " + version + ".");
        }
        String filters = opts.getOrDefault("disable-filters", "");
        if (!inputs.containsKey("blacklist") && !filterNames(filters).contains("blacklist"))
            throw new IOException("Provide --blacklist for the matching human assembly, or explicitly disable that filter with --disable-filters blacklist.");
        var args = new ArrayList<String>();
        for (String key : FILES) if (inputs.containsKey(key)) args.addAll(List.of(SWITCHES.get(key), inputs.get(key).toString()));
        if (opts.containsKey("strandedness")) {
            String strand = opts.get("strandedness");
            if (!Set.of("auto", "yes", "no", "reverse").contains(strand))
                throw new IOException("Use --strandedness auto, yes, no or reverse.");
            args.addAll(List.of("-s", strand));
        }
        if (opts.containsKey("disable-filters")) args.addAll(List.of("-f", required(opts, "disable-filters")));
        if (opts.containsKey("fusion-transcript")) args.add("-T");
        if (opts.containsKey("peptide-sequence")) args.add("-P");
        if (opts.containsKey("read-identifiers")) args.add("-I");
        if (opts.containsKey("discarded-details")) args.add("-X");
        args.addAll(List.of("-o", results.resolve("fusions.tsv").toString(), "-O", results.resolve("fusions.discarded.tsv").toString()));
        return args;
    }

    private static List<String> filterNames(String filters) {
        return Arrays.asList(filters.split("[,\\s]+"));
    }

    private static Path selectExecutable(Map<String,String> opts, String version) throws IOException {
        List<Path> candidates = new ArrayList<>();
        if (opts.containsKey("executable")) candidates.add(Path.of(required(opts, "executable")));
        else {
            candidates.add(Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "arriba", version, "bin", "arriba"));
            for (String part : System.getenv().getOrDefault("PATH", "").split(File.pathSeparator)) {
                if (!part.isBlank()) candidates.add(Path.of(part, "arriba"));
            }
        }
        for (Path path : candidates) if (Files.isRegularFile(path) && Files.isExecutable(path)) return path.toRealPath();
        return null;
    }

    private static int execute(List<String> args, Path work, Path log) throws IOException, InterruptedException {
        Process process = new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            return process.waitFor();
        } catch (InterruptedException e) {
            process.descendants().forEach(ProcessHandle::destroyForcibly);
            process.destroyForcibly();
            process.waitFor();
            throw e;
        }
    }

    private static List<String> diagnostics(Path log) throws IOException {
        var notices = new LinkedHashSet<String>();
        try (var reader = Files.newBufferedReader(log)) {
            String line;
            while ((line = reader.readLine()) != null)
                if (DIAGNOSTIC.matcher(line).find()) notices.add(line);
        }
        return new ArrayList<>(notices);
    }

    static long reportRows(Path path, String version) throws IOException {
        if (!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Missing original Arriba table " + path.getFileName() + ". Inspect arriba.log.");
        try (var reader = Files.newBufferedReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty Arriba report: " + path.getFileName());
            List<String> columns = Arrays.asList(header.split("\\t", -1));
            if (!header.equals(version.equals("1.2.0") ? HEADER_120 : HEADER_230))
                throw new IOException("Unexpected Arriba " + version + " report schema in " + path.getFileName() + ". Inspect the selected release and arriba.log.");
            long rows = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.split("\\t", -1);
                if (fields.length != columns.size()) throw new IOException("Incomplete Arriba row " + (rows + 2) + " in " + path.getFileName());
                for (String key : SUPPORT) {
                    try {
                        if (Long.parseLong(fields[columns.indexOf(key)]) < 0) throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Invalid " + key + " at row " + (rows + 2) + " in " + path.getFileName(), e);
                    }
                }
                for (String key : List.of("breakpoint1", "breakpoint2")) {
                    String value = fields[columns.indexOf(key)];
                    int split = value.lastIndexOf(':');
                    try {
                        if (split <= 0 || Long.parseLong(value.substring(split + 1)) < 1) throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Invalid " + key + " at row " + (rows + 2) + " in " + path.getFileName(), e);
                    }
                }
                rows++;
            }
            return rows;
        }
    }

    private static int problem(Path dir, Map<String,Object> manifest, PrintStream err, int code, String message) throws IOException {
        String detail = (code == 3 ? "SKIPPED. " : "ERROR. ") + message + "\nInspect the run directory and use a new output directory when retrying.\n";
        Files.writeString(dir.resolve("WARNINGS.md"), "# Warnings and required actions\n\n" + detail);
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        err.print(detail);
        return code;
    }

    private ArribaCli() { }
}
