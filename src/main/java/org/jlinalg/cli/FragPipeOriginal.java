/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.Reader;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Properties;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Runs a supplied FragPipe installation with a workflow and LC-MS manifest. */
final class FragPipeOriginal {
    private FragPipeOriginal() {}
    private static final List<String> CONFIG = List.of("config-msfragger", "config-philosopher",
            "config-python", "config-tools-folder", "config-diann");
    private static final String GUIDE = "See fragpipe run-original --help and docs/literature/fragpipe/README.md.";
    private static final String HELP = """
            fragpipe run-original --executable PATH --workflow FILE --manifest FILE --out NEW
            fragpipe dry-run-original --executable PATH --workflow FILE --manifest FILE --out NEW
              [--fasta FASTA] [--threads N] [--ram GB] [--timeout-seconds SECONDS]
              [--config-msfragger JAR] [--config-philosopher EXE] [--config-tools-folder DIR]
              [--config-diann EXE] [--config-python PATH]
            Set FRAGPIPE_EXECUTABLE or give the path to the installed FragPipe launcher.
            Supply a FragPipe workflow and a headerless tab-delimited .fp-manifest with spectrum path,
            experiment, bioreplicate and data type. Relative spectrum paths are resolved from the manifest.
            --fasta sets database.db-path in the workflow copy. Configuration switches must be supported
            by the installed edition. Supply your own licensed tools for steps that require them.
            A plan requires the original dry-run marker. An LFQ analysis requires the original finalizer
            and a newly generated protein report with protein groups. Inspect original.log and WARNINGS.md.
            """;

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help", "-h", "--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = new HashSet<>(CONFIG);
            allowed.addAll(List.of("executable", "workflow", "manifest", "fasta", "threads", "ram", "timeout-seconds", "out"));
            var raw = new ArrayList<>(Arrays.asList(args));
            boolean flag = raw.remove("--dry-run");
            boolean plan = operation.equals("dry-run-original") || flag;
            var options = FollowupSupport.options(raw.toArray(String[]::new), allowed);
            return VariantScoreAnalysis.execute("FragPipe", plan ? "dry-run-original" : "run-original", options, out, err,
                    (work, record, warnings) -> execute(plan, options, work, record));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". " + GUIDE);
            return 2;
        }
    }

    private static void execute(boolean plan, Map<String,String> options, Path work, Map<String,Object> record)
            throws Exception {
        Path root = work.getParent();
        Path workflow = file(FollowupSupport.required(options, "workflow"), "Restore the saved FragPipe workflow and set --workflow");
        Path inputManifest = file(FollowupSupport.required(options, "manifest"), "Restore the spectrum manifest and set --manifest");
        String launcher = options.getOrDefault("executable", System.getenv("FRAGPIPE_EXECUTABLE"));
        if (launcher == null || launcher.isBlank())
            throw new VariantScoreAnalysis.Unavailable("Set --executable or FRAGPIPE_EXECUTABLE to your installed FragPipe launcher");
        Path executable = file(launcher, "Set --executable to your installed FragPipe launcher");
        Path inputs = Files.createDirectory(root.resolve("inputs"));
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(options, "threads", 1, 1, Integer.MAX_VALUE);
        int ram = FollowupSupport.integer(options, "ram", 0, 0, Integer.MAX_VALUE);
        record.put("workflow_source_sha256", FollowupSupport.hash(workflow));
        record.put("manifest_source_sha256", FollowupSupport.hash(inputManifest));
        record.put("launcher_sha256", FollowupSupport.hash(executable));
        record.put("requested_mode", plan ? "upstream-plan" : "upstream-execution");
        Path help = root.resolve("launcher-help.log");
        int helpExit = process(executable, List.of("--help"), work, help, Math.min(120, timeout));
        String capabilities = new String(Files.readAllBytes(help), java.nio.charset.StandardCharsets.UTF_8);
        record.put("launcher_help_exit_code", helpExit);
        if ((helpExit != 0 && helpExit != 1) || !capabilities.contains("--headless") || !capabilities.contains("--workflow")
                || !capabilities.contains("--manifest") || !capabilities.contains("--workdir"))
            throw new VariantScoreAnalysis.Unavailable("The launcher did not advertise FragPipe headless mode. "
                    + "Inspect launcher-help.log and supply a supported FragPipe installation with its Java runtime");
        if (plan && !capabilities.contains("--dry-run"))
            throw new VariantScoreAnalysis.Unavailable("Select a FragPipe edition advertising --dry-run; see launcher-help.log");

        Path effectiveManifest = inputs.resolve("spectra.fp-manifest");
        int spectra = prepareManifest(inputManifest, effectiveManifest);
        record.put("manifest_spectra", spectra);
        Path effectiveWorkflow = inputs.resolve("effective.workflow");
        prepareWorkflow(workflow, effectiveWorkflow, options.get("fasta"), record);
        Path results = Files.createDirectory(work.resolve("results"));
        var arguments = new ArrayList<>(List.of("--headless", "--workflow", effectiveWorkflow.toString(),
                "--manifest", effectiveManifest.toString(), "--workdir", results.toString(), "--threads",
                String.valueOf(threads), "--ram", String.valueOf(ram)));
        if (plan) arguments.add("--dry-run");
        for (String key : CONFIG) {
            if (!options.containsKey(key)) continue;
            String flag = "--" + key;
            if (!Pattern.compile(Pattern.quote(flag) + "(?![\\w-])").matcher(capabilities).find())
                throw new IllegalArgumentException(flag + " is unsupported by this FragPipe edition. Inspect launcher-help.log");
            Path value = Path.of(options.get(key)).toAbsolutePath().normalize();
            if (!Files.exists(value) || (key.equals("config-tools-folder") && !Files.isDirectory(value)))
                throw new VariantScoreAnalysis.Unavailable("Restore the private installation for " + flag + " at " + value);
            arguments.add(flag);
            arguments.add(value.toString());
        }
        record.put("upstream_arguments", arguments);
        Path log = root.resolve("original.log");
        try {
            int exit = process(executable, arguments, results, log, timeout);
            record.put("upstream_exit_code", exit);
            var outcome = inspectLog(log);
            if (exit != 0 || (!outcome.plan && !outcome.finished)) {
                if (outcome.missing != null) throw new VariantScoreAnalysis.Unavailable(outcome.missing + ". Inspect original.log");
                throw new IOException("FragPipe exited " + exit + " without a successful requested operation. Inspect original.log");
            }
            if (plan) {
                if (!outcome.plan || outcome.finished) throw new IOException("Expected FragPipe's dry-run completion in original.log");
                record.put("result_type", "upstream-command-plan");
            } else {
                if (!outcome.finished || outcome.plan) throw new IOException("FragPipe did not report completed execution. Inspect original.log");
                record.put("protein_reports", reports(results));
                record.put("result_type", "upstream-protein-report");
            }
        } catch (Exception e) {
            boolean partial;
            try (var contents = Files.list(results)) { partial = contents.findAny().isPresent(); }
            if (partial) Files.move(results, root.resolve("incomplete-results"));
            throw e;
        }
    }

    private static Path file(String name, String action) throws IOException {
        Path path = Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new VariantScoreAnalysis.Unavailable(action + " (" + path + ")");
        return path;
    }

    static int prepareManifest(Path input, Path output) throws IOException {
        var seen = new HashSet<Path>();
        try (var reader = Files.newBufferedReader(input); var writer = Files.newBufferedWriter(output)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("//") || line.startsWith("#")) continue;
                var fields = line.split("\t", -1);
                if (fields.length > 4 || fields[0].isBlank())
                    throw new IOException("Invalid spectrum manifest row. Supply 1 to 4 tab-separated fields");
                Path spectrum = input.toAbsolutePath().getParent().resolve(fields[0]).normalize();
                if (!Files.exists(spectrum)) throw new VariantScoreAnalysis.Unavailable("Restore the LC-MS input named in the manifest: " + spectrum);
                if (!seen.add(spectrum.toRealPath())) throw new IOException("Repeated spectrum path in manifest: " + spectrum);
                if (fields.length > 1) {
                    String experiment = fields[1].strip();
                    if (experiment.equals(".") || experiment.equals("..") || experiment.contains("/")
                            || experiment.contains("\\") || experiment.contains(":"))
                        throw new IOException("Use an experiment label without directory components: " + fields[1]);
                }
                if (fields.length > 2 && !fields[2].isBlank()) {
                    try { Integer.parseInt(fields[2].strip()); }
                    catch (NumberFormatException e) { throw new IOException("Expected an integer bioreplicate for " + spectrum); }
                }
                fields[0] = spectrum.toString();
                writer.write(String.join("\t", fields));
                writer.write('\n');
            }
        }
        if (seen.isEmpty()) throw new IOException("The spectrum manifest contains no LC-MS input paths");
        return seen.size();
    }

    static void prepareWorkflow(Path source, Path target, String override, Map<String,Object> record) throws IOException {
        var settings = new Properties();
        try (Reader reader = Files.newBufferedReader(source)) { settings.load(reader); }
        if (settings.isEmpty()) throw new IOException("Supply a nonempty FragPipe workflow");
        boolean search = Boolean.parseBoolean(settings.getProperty("msfragger.run-msfragger", "true").trim());
        String db = override == null ? settings.getProperty("database.db-path", "").strip() : override;
        if (db.isBlank()) {
            if (search) throw new VariantScoreAnalysis.Unavailable("Supply --fasta with the search database including the intended targets, contaminants and decoys");
            Files.copy(source, target);
            return;
        }
        Path path = override == null ? source.toAbsolutePath().getParent().resolve(db) : Path.of(db);
        path = file(path.toString(), "Supply the search database with --fasta");
        int entries = 0;
        boolean sequence = false;
        try (var reader = Files.newBufferedReader(path)) {
            String line;
            while ((line = reader.readLine()) != null) {
                line = line.strip();
                if (line.isEmpty()) continue;
                if (line.startsWith(">")) {
                    if ((entries > 0 && !sequence) || line.substring(1).isBlank())
                        throw new IOException("Empty protein or header in FASTA: " + path);
                    entries++;
                    sequence = false;
                } else {
                    if (entries == 0 || !PROTEIN_SEQUENCE.matcher(line).matches())
                        throw new IOException("Invalid protein FASTA. Check the file contents and supply a valid database with --fasta: " + path);
                    sequence = true;
                }
            }
        }
        if (!sequence) throw new IOException("The FASTA contains zero protein sequences or an empty last entry: " + path);
        // Preserve vendor comments, ordering, and unknown properties; append one escaped path override.
        var databaseSetting = new Properties();
        databaseSetting.setProperty("database.db-path", path.toString());
        var encoded = new StringWriter();
        databaseSetting.store(encoded, null);
        String setting = encoded.toString().lines().filter(line -> line.startsWith("database.db-path=")).findFirst().orElseThrow();
        Files.copy(source, target);
        Files.writeString(target, "\n\n" + setting + "\n", java.nio.file.StandardOpenOption.APPEND);
        record.put("database_path", path.toString());
        record.put("database_entries", entries);
        record.put("database_sha256", FollowupSupport.hash(path));
    }

    private static final Pattern PROTEIN_SEQUENCE = Pattern.compile("[A-Za-z*]+");
    private static final Pattern FINISHED = Pattern.compile("=+ALL JOBS DONE IN [0-9]+(?:[.,][0-9]+)? MINUTES=+");
    private record Outcome(boolean plan, boolean finished, String missing) {}
    private static Outcome inspectLog(Path path) throws IOException {
        boolean plan = false, finished = false;
        String missing = null;
        try (var reader = new java.io.BufferedReader(new java.io.InputStreamReader(
                Files.newInputStream(path), java.nio.charset.StandardCharsets.UTF_8))) {
            String line;
            while ((line = reader.readLine()) != null) {
                String text = line.strip(), lower = text.toLowerCase(Locale.ROOT);
                if (text.endsWith("It's a dry-run, not running the commands.")) plan = true;
                if (FINISHED.matcher(text).find()) finished = true;
                if (lower.contains("msfragger was not configured") || lower.contains("msfragger is currently required")
                        || lower.contains("msfragger path or version does not exist") || lower.contains("could not find msfragger") || lower.contains("msfragger is not configured"))
                    missing = "Configure your own licensed MSFragger through the installed FragPipe or supply its supported --config option";
                else if (lower.contains("ionquant was not configured") || lower.contains("ionquant is currently required"))
                    missing = "Configure a permitted IonQuant installation for this workflow";
            }
        }
        return new Outcome(plan, finished, missing);
    }

    private static Map<String,Long> reports(Path dir) throws IOException {
        Map<String,Long> counts = new LinkedHashMap<>();
        try (var files = Files.walk(dir)) {
            for (var path : files.filter(p -> Set.of("combined_protein.tsv", "protein.tsv").contains(p.getFileName().toString())
                    && Files.isRegularFile(p, java.nio.file.LinkOption.NOFOLLOW_LINKS)).sorted().toList()) {
                try (var reader = Files.newBufferedReader(path)) {
                    String first = reader.readLine();
                    if (first == null) throw new IOException("Empty protein report: " + path.getFileName());
                    var headers = Arrays.asList(first.split("\t", -1));
                    int protein = headers.indexOf("Protein");
                    boolean quantitative = headers.stream().anyMatch(h -> h.equals("Intensity")
                            || h.endsWith(" Intensity") || h.equals("Spectral Count") || h.endsWith(" Spectral Count"));
                    if (protein < 0 || !headers.contains("Protein ID") || !quantitative || !(headers.contains("Protein Probability")
                            || headers.contains("Indistinguishable Proteins") || headers.contains("Total Peptides")))
                        throw new IOException("Unexpected FragPipe protein report header: " + path.getFileName());
                    long n = 0; String row;
                    while ((row = reader.readLine()) != null) {
                        String[] fields = row.split("\t", -1);
                        if (fields.length != headers.size() || fields[protein].isBlank())
                            throw new IOException("Malformed protein group in " + path.getFileName() + " at data row " + (n + 1));
                        n++;
                    }
                    counts.put(dir.relativize(path).toString(), n);
                }
            }
        }
        if (counts.values().stream().noneMatch(n -> n > 0))
            throw new IOException("No newly generated protein report with a protein group. Inspect original.log and incomplete-results");
        return counts;
    }

    private static int process(Path executable, List<String> args, Path cwd, Path log, int timeout) throws Exception {
        var command = new ArrayList<String>();
        var environment = new LinkedHashMap<String,String>();
        Path driver = null;
        String name = executable.getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.endsWith(".bat") || name.endsWith(".cmd")) {
            if (!System.getProperty("os.name").startsWith("Windows"))
                throw new VariantScoreAnalysis.Unavailable("Use the Linux FragPipe launcher on this system");
            // Batch launchers are reparsed by cmd.exe, including the launcher's own %* expansion.
            var tokens = new ArrayList<String>();
            tokens.add(executable.toString());
            tokens.addAll(args);
            var line = new ArrayList<String>();
            for (int i = 0; i < tokens.size(); i++) {
                String token = tokens.get(i);
                if (token.chars().anyMatch(c -> c < 32 || "\"%!".indexOf(c) >= 0))
                    throw new IOException("Choose Windows paths without quotes, percent signs, exclamation marks or control characters");
                String key = "OMICSMATIC_FRAGPIPE_ARG_" + i;
                environment.put(key, token);
                line.add("\"%" + key + "%\"");
            }
            driver = Files.createTempFile(cwd, "omicsmatic-fragpipe-", ".cmd");
            Files.writeString(driver, "@echo off\r\nsetlocal DisableDelayedExpansion\r\n" + String.join(" ", line) + "\r\n");
            command.add(Path.of(System.getenv("SystemRoot"), "System32", "cmd.exe").toString());
            command.addAll(List.of("/d", "/v:off", "/c", driver.getFileName().toString()));
        } else {
            command.add(executable.toString());
            command.addAll(args);
        }
        Process process = null;
        try {
            var builder = new ProcessBuilder(command).directory(cwd.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile());
            builder.environment().putAll(environment);
            try {
                process = builder.start();
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch FragPipe. Check the executable, interpreter and permissions: " + e.getMessage());
            }
            if (process.waitFor(timeout, TimeUnit.SECONDS)) return process.exitValue();
            throw new IOException("FragPipe exceeded --timeout-seconds " + timeout + ". Inspect the log and select a longer timeout");
        } finally {
            if (process != null && process.isAlive()) {
                var children = process.descendants().toList();
                for (int i = children.size() - 1; i >= 0; i--) children.get(i).destroyForcibly();
                process.destroyForcibly();
                process.waitFor(10, TimeUnit.SECONDS);
                for (var child : children) {
                    if (child.isAlive()) child.onExit().get(10, TimeUnit.SECONDS);
                }
            }
            if (driver != null) Files.deleteIfExists(driver);
        }
    }
}
