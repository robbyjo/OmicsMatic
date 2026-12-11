/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;

/** Calls a user-provided Illumina BCL Convert installation for eligible instrument runs. */
final class BclConvertOriginal {
    private BclConvertOriginal() {}

    private static final String RUNTIME = "Supply your licensed BCL Convert executable with --executable or "
            + "BCL_CONVERT_EXECUTABLE on an eligible internal Linux host. Use data and instruments covered by your terms";
    private static final String HELP = """
            bcl-convert convert-original --run-folder RUN --sample-sheet CSV --out NEW
                [--executable PATH] [--require-version VERSION] [--timeout-seconds N]
            Supply your licensed Linux BCL Convert executable or set BCL_CONVERT_EXECUTABLE.
            The Illumina standalone terms restrict eligible instruments, datasets and hosts.
            Supply the completed instrument run and the matching original sample sheet. Use
            --require-version 3.6.3 for P051 or 3.9.3 for P158. P029 reports no version.
            This command requests strict, whole-run conversion to conventional gzipped FASTQ.
            NEW/fastqs contains vendor products. fastq-list-relative.csv there uses paths
            relative to that directory. NEW/WARNINGS.md gives required actions on failure.
            """;
    private static final Pattern VERSION = Pattern.compile(
            "(?im)^.*?\\bbcl[ -]?conv(?:ert|ersion)\\b[^\\r\\n]*?\\b([0-9]+\\.[0-9]+\\.[0-9]+(?:\\.[0-9]+)?)\\b");
    private static final Pattern NUMBER = Pattern.compile("(?im)\\bversion\\s*[:=]?\\s*v?([0-9]+\\.[0-9]+\\.[0-9]+(?:\\.[0-9]+)?)\\b");
    private static final Pattern TEMPLATE = Pattern.compile("^(.+)_R([12])_([0-9]+)\\.fastq\\.gz$");
    private static final CSVFormat HEADER = CSVFormat.DEFAULT.builder()
            .setHeader().setSkipHeaderRecord(true).setCommentMarker('#').get();

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opt = FollowupSupport.options(args, Set.of("run-folder", "sample-sheet", "out", "executable",
                    "require-version", "timeout-seconds"));
            return VariantScoreAnalysis.execute("BCL-Convert", "convert-original", opt, out, err,
                    (work, record, warnings) -> execute(opt, work, record, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bcl-convert convert-original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opt, Path work, Map<String,Object> record,
                                List<String> warnings) throws Exception {
        String requested = opt.get("require-version");
        if (requested != null && !requested.matches("[0-9]+(?:\\.[0-9]+){2,3}"))
            throw new IllegalArgumentException("Use a numeric release such as 3.9.3 for --require-version");
        int timeout = FollowupSupport.integer(opt, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        String program = opt.getOrDefault("executable", System.getenv("BCL_CONVERT_EXECUTABLE"));
        if (program == null || program.isBlank()) throw new VariantScoreAnalysis.Unavailable(RUNTIME);
        Path exe = Path.of(program);
        if (!exe.isAbsolute() || !Files.isRegularFile(exe) || !Files.isExecutable(exe))
            throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". Provide the absolute path to the executable");
        Path run = Path.of(FollowupSupport.required(opt, "run-folder")).toAbsolutePath().normalize();
        Path sheet = Path.of(FollowupSupport.required(opt, "sample-sheet")).toAbsolutePath().normalize();
        Path runInfo = run.resolve("RunInfo.xml");
        if (!Files.isRegularFile(runInfo) || !Files.isDirectory(run.resolve("Data/Intensities/BaseCalls")))
            throw new VariantScoreAnalysis.Unavailable("Provide a complete instrument run with RunInfo.xml and Data/Intensities/BaseCalls");
        if (!Files.isRegularFile(sheet) || Files.size(sheet) == 0)
            throw new VariantScoreAnalysis.Unavailable("Provide the original nonempty sample sheet for this instrument run");
        if (work.toRealPath().startsWith(run.toRealPath()))
            throw new IllegalArgumentException("Choose an output directory outside the instrument run");
        Path root = work.getParent();
        Path versionLog = root.resolve("version.log");
        int versionExit = process(List.of(exe.toString(), "--version"), work, versionLog, Math.min(timeout, 60));
        String banner = Files.readString(versionLog).strip();
        var matched = VERSION.matcher(banner);
        if (versionExit != 0) throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". Inspect version.log");
        String version;
        if (matched.find()) {
            version = matched.group(1);
        } else {
            var release = NUMBER.matcher(banner);
            Path helpLog = root.resolve("runtime-help.log");
            process(List.of(exe.toString(), "--help"), work, helpLog, Math.min(timeout, 60));
            String help = Files.readString(helpLog);
            if (!release.find() || !help.contains("--bcl-input-directory") || !help.contains("--sample-sheet")
                    || !help.contains("--output-directory") || !help.contains("--strict-mode"))
                throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". Unrecognized converter/version. Inspect version.log and runtime-help.log");
            version = release.group(1);
        }
        record.put("bcl_convert_version", version);
        if (requested != null && !version.equals(requested))
            throw new VariantScoreAnalysis.Unavailable("Requested BCL Convert " + requested + ", found " + version + ". Supply the matching executable");
        record.put("executable_sha256", FollowupSupport.hash(exe));
        String sheetHash = FollowupSupport.hash(sheet), infoHash = FollowupSupport.hash(runInfo);
        record.put("sample_sheet_sha256", sheetHash);
        record.put("run_info_sha256", infoHash);
        var command = List.of(exe.toString(), "--bcl-input-directory", run.toString(), "--sample-sheet", sheet.toString(),
                "--strict-mode", "true", "--output-directory", "fastqs");
        record.put("original_arguments", command);
        int exit = process(command, work, root.resolve("original.log"), timeout);
        record.put("original_exit_code", exit);
        if (exit != 0) throw new IOException("BCL Convert exited " + exit + ". Inspect original.log and restore the run or correct its sample sheet");
        if (!sheetHash.equals(FollowupSupport.hash(sheet)) || !infoHash.equals(FollowupSupport.hash(runInfo)))
            throw new IOException("The sample sheet or RunInfo.xml changed. Supply a stable completed run");
        Path results = work.resolve("fastqs");
        long pfReads = validateProducts(results, record);
        if (pfReads == 0) warnings.add("The run delivered zero passing-filter reads. Review run and demultiplexing metrics before downstream analysis.");
        Path vendorWarning = results.resolve("Logs/Warnings.log");
        if (Files.isRegularFile(vendorWarning) && Files.size(vendorWarning) > 0)
            warnings.add("Inspect fastqs/Logs/Warnings.log for the original converter's warnings before using these reads.");
    }

    private static int process(List<String> arguments, Path work, Path log, int timeout) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(arguments).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". Launch failed: " + e.getMessage());
        }
        try {
            if (child.waitFor(timeout, TimeUnit.SECONDS)) return child.exitValue();
            throw new IOException("BCL Convert exceeded the timeout. Inspect " + log.getFileName() + " and adjust --timeout-seconds");
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor(10, TimeUnit.SECONDS);
            }
        }
    }

    /** Checks every template chunk, counts R1 once, checks mates, and preserves the original vendor reports. */
    static long validateProducts(Path results, Map<String,Object> record) throws IOException {
        Path stats = results.resolve("Reports/Demultiplex_Stats.csv");
        Path list = results.resolve("Reports/fastq_list.csv");
        if (!Files.isRegularFile(list)) list = results.resolve("fastq_list.csv");
        if (!Files.isRegularFile(stats) || !Files.isRegularFile(list))
            throw new IOException("Original output lacks Demultiplex_Stats.csv or fastq_list.csv. Inspect original.log and use conventional FASTQ output");
        long pfReads = 0, rows = 0;
        try (var input = Files.newBufferedReader(stats); var csv = HEADER.parse(input)) {
            if (!csv.getHeaderMap().keySet().containsAll(Set.of("Lane", "SampleID", "# Reads")))
                throw new IOException("Demultiplex_Stats.csv lacks Lane, SampleID or # Reads");
            for (var row : csv) {
                long reads = Long.parseLong(row.get("# Reads"));
                if (reads < 0 || row.get("Lane").isBlank() || row.get("SampleID").isBlank())
                    throw new IOException("Invalid PF counts or labels in Demultiplex_Stats.csv");
                pfReads = Math.addExact(pfReads, reads);
                rows++;
            }
        }
        if (rows == 0) throw new IOException("Demultiplex_Stats.csv contains no sample/lane rows");
        Map<Path,Long> counts = new LinkedHashMap<>();
        long observed = 0;
        try (var files = Files.walk(results)) {
            for (Path path : files.filter(Files::isRegularFile).sorted().toList()) {
                var name = TEMPLATE.matcher(path.getFileName().toString());
                if (!name.matches()) continue;
                long n = countFastq(path);
                counts.put(path, n);
                if (name.group(2).equals("1")) observed = Math.addExact(observed, n);
            }
        }
        if (counts.isEmpty() || pfReads != observed)
            throw new IOException("Gzipped R1 FASTQ count " + observed + " disagrees with " + pfReads
                    + " reported passing-filter templates, or template FASTQs are missing. Inspect the reports and the output settings");
        writeRelativeList(results, list, counts);
        for (var entry : counts.entrySet()) {
            Path file = entry.getKey();
            var name = TEMPLATE.matcher(file.getFileName().toString());
            if (name.matches() && name.group(2).equals("2")) {
                Path first = file.resolveSibling(name.group(1) + "_R1_" + name.group(3) + ".fastq.gz");
                if (!entry.getValue().equals(counts.get(first)))
                    throw new IOException("Missing or unequal paired FASTQ records for " + file.getFileName());
            }
        }
        record.put("template_fastq_files", counts.size());
        record.put("pf_templates", pfReads);
        record.put("demultiplex_stats_sha256", FollowupSupport.hash(stats));
        return pfReads;
    }

    private static void writeRelativeList(Path results, Path list, Map<Path,Long> counts) throws IOException {
        try (var reader = Files.newBufferedReader(list); var csv = HEADER.parse(reader);
             var writer = Files.newBufferedWriter(results.resolve("fastq-list-relative.csv"))) {
            var columns = csv.getHeaderNames();
            var listed = new HashSet<Path>();
            if (!columns.containsAll(List.of("RGSM", "Read1File", "Read2File")))
                throw new IOException("fastq_list.csv lacks RGSM, Read1File or Read2File");
            writeRow(writer, columns);
            for (var row : csv) {
                var values = new ArrayList<String>();
                for (String key : columns) {
                    String raw = row.get(key);
                    if (key.equals("Read1File") || key.equals("Read2File")) {
                        if (key.equals("Read1File") && raw.isBlank()) throw new IOException("A listed sample is missing Read1File");
                        if (!raw.isBlank()) {
                            Path named = Path.of(raw);
                            Path target = results.resolve(named).normalize();
                            if (!counts.containsKey(target)) target = results.getParent().resolve(named).normalize();
                            if (!counts.containsKey(target) || !target.startsWith(results))
                                throw new IOException("FASTQ list references absent output " + raw);
                            var name = TEMPLATE.matcher(target.getFileName().toString());
                            String mate = key.equals("Read1File") ? "1" : "2";
                            if (!name.matches() || !name.group(2).equals(mate))
                                throw new IOException("Unexpected template mate for " + key + " in fastq_list.csv");
                            listed.add(target);
                            raw = results.relativize(target).toString().replace('\\', '/');
                        }
                    }
                    values.add(raw);
                }
                writeRow(writer, values);
            }
            for (Path file : counts.keySet()) {
                if (!file.getFileName().toString().startsWith("Undetermined_S0_") && !listed.contains(file))
                    throw new IOException("Template FASTQ missing from fastq_list.csv: " + file.getFileName());
            }
        }
    }

    private static void writeRow(Writer writer, List<String> fields) throws IOException {
        for (int i = 0; i < fields.size(); i++) CSVFormat.DEFAULT.print(fields.get(i), writer, i == 0);
        writer.write('\n');
    }

    private static long countFastq(Path file) throws IOException {
        long count = 0;
        try (var in = FollowupSupport.textReader(file)) {
            for (String name; (name = in.readLine()) != null;) {
                String seq = in.readLine(), plus = in.readLine(), qual = in.readLine();
                if (!name.startsWith("@") || seq == null || plus == null || !plus.startsWith("+")
                        || qual == null || seq.length() != qual.length())
                    throw new IOException("Incomplete FASTQ record " + (count + 1) + " in " + file.getFileName());
                count++;
            }
        }
        return count;
    }
}
