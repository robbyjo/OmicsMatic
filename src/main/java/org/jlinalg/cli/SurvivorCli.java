/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.concurrent.TimeUnit;

/** Ordered merge of pre-existing structural variant calls with the study releases. */
public final class SurvivorCli {
    private SurvivorCli() {}

    private static final String HELP = """
            survivor merge --profile NAME --inputs FILE.tsv --runtime DIR --out NEW [--timeout SECONDS]
              p102-paper and p102-script use different reported final merge settings.
              p102-reads runs the earlier long-read merge.
              WARNING p102-contigs preserves support -1, which suppresses output on tested Linux.
              Use this profile for diagnostics only. Do not pass its empty result to a final merge.
              p248 requires five prefiltered files in order. See docs/literature/survivor.md.
              Use a TSV headed label and path. Prepare a runtime with survivor/prepare.py.
              Timeout applies per command (default 86400 seconds).
              SKIP3 restore inputs or software. FAIL2 check options, files and log.
              NO_RESULT means no variant records. Inspect WARNINGS.md and analysis-status.json.
              See docs/literature/survivor.md for installation and supported layouts.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && "merge".equals(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!args[0].equals("merge")) throw new IllegalArgumentException("Expected survivor merge");
            String tool = "survivor";
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                    "inputs", "profile", "runtime", "out", "timeout"));
            FollowupSupport.externalTransaction(options, "survivor " + args[0], (root, manifest) -> {
                String status;
                manifest.put("required_tool", tool);
                Path dir = Files.createDirectory(root.resolve("run"));
                try {
                    long count = merge(options, root, dir, manifest, warnings);
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0)
                        warnings.add("NO_RESULT. No merged records. Check the thresholds and parser counts in inputs.tsv.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Run docs/literature/survivor/prepare.py for " + tool + " and check file paths. " :
                            "FAIL2. Check the " + tool + " version, input layout and options. ") + message(ex) +
                            ". See survivor --help and retry in a new directory.");
                }
                if (code[0] == 0)
                    for (String name : List.of("merged.vcf", "inputs.tsv", "support.tsv", "summary.tsv"))
                        Files.move(dir.resolve(name), root.resolve(name));
                FollowupSupport.removeTree(dir);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# survivor — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. " + message(ex) + ". See survivor --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("File changed during merge");
    }


    record Profile(String version, List<String> options, List<String> order) {
        int minSupport() { return Math.max(1, Integer.parseInt(options.get(1))); }
    }
    private static final List<String> FINAL = List.of("contig","pacbio");
    private static final List<String> FIVE = List.of("cuteSV","pbsv","Sniffles","SVIM","SyRI");

    static Profile profile(String name) throws IOException {
        return switch (name) {
            case "p102-paper" -> new Profile("1.0.3", List.of("10","1","1","1","0","50"), FINAL);
            case "p102-script" -> new Profile("1.0.3", List.of("100","1","1","-1","-1","50"), FINAL);
            case "p102-reads" -> new Profile("1.0.3", List.of("10","1","1","1","0","50"), List.of());
            case "p102-contigs" -> new Profile("1.0.3", List.of("100","-1","1","1","-1","-1"), List.of());
            case "p248" -> new Profile("1.0.6", List.of("1000","2","1","1","0","20"), FIVE);
            default -> throw new IOException("Choose p102-paper, p102-script, p102-contigs, p102-reads or p248");
        };
    }

    record Source(String label, Path path) {}

    static List<Source> sources(Path table, Profile profile) throws IOException {
        var result = new ArrayList<Source>();
        var labels = new HashSet<String>();
        var identities = new HashSet<Object>();
        try (var in = Files.newBufferedReader(table)) {
            if (!"label\tpath".equals(in.readLine())) throw new IOException("Use a tab-separated label and path header");
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t",-1);
                if (row.length != 2 || !row[0].matches("[A-Za-z0-9_.-]+") || !labels.add(row[0])
                        || row[1].isBlank() || row[1].chars().anyMatch(Character::isISOControl))
                    throw new IOException("Check label, uniqueness and path on line " + (result.size() + 2));
                Path path = table.toAbsolutePath().resolveSibling(row[1]).normalize();
                if (!Files.isRegularFile(path))
                    throw new VariantScoreAnalysis.Unavailable("Restore input " + row[0] + " at " + path);
                var key = Files.readAttributes(path, java.nio.file.attribute.BasicFileAttributes.class).fileKey();
                if (!identities.add(key == null ? path.toRealPath() : key))
                    throw new IOException("Same VCF supplied twice. Supply one independent input per label");
                result.add(new Source(row[0],path));
            }
        }
        if (result.size() < 2) throw new IOException("Supply at least two VCF inputs");
        if (!profile.order().isEmpty() && !profile.order().equals(result.stream().map(Source::label).toList()))
            throw new IOException("Expected ordered labels " + profile.order());
        return result;
    }


    static void stage(Path input, Path plain) throws IOException {
        try (var raw = new BufferedInputStream(Files.newInputStream(input))) {
            raw.mark(2);
            boolean gz = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            try (InputStream in = gz ? new GZIPInputStream(raw) : raw;
                 OutputStream out = new BufferedOutputStream(Files.newOutputStream(plain, StandardOpenOption.CREATE_NEW))) {
                // Normalize CRLF only. The legacy parser can ignore a final line without an LF.
                byte[] b = new byte[65536];
                boolean cr = false, lf = false;
                for (int n; (n = in.read(b)) != -1;) {
                    int start = 0;
                    for (int i = 0; i < n; i++) {
                        lf = b[i] == '\n';
                        if (cr && !lf || b[i] == 0) throw new IOException("Unexpected CR or NUL in VCF");
                        cr = b[i] == '\r';
                        if (cr) {
                            out.write(b,start,i-start);
                            start = i+1;
                        }
                    }
                    out.write(b,start,n-start);
                }
                if (!lf) throw new IOException("Restore complete VCF with final newline");
            }
        }
    }

    private static AnalysisFileSupport.Pin track(Path path, List<AnalysisFileSupport.Pin> pins) throws IOException {
        var pin = AnalysisFileSupport.Pin.read(path);
        pins.add(pin);
        return pin;
    }

    static Path runtime(Path home, String version, List<AnalysisFileSupport.Pin> pins,
                        Map<String,Object> manifest) throws IOException {
        var marker = track(home.resolve("runtime.tsv"),pins);
        var binary = track(home.resolve("SURVIVOR"),pins);
        var license = track(home.resolve("LICENSE"),pins);
        String revision = version.equals("1.0.3") ? "91544846df0529b9742bac561de29f8841fb2bec"
                : "05c3fe56e5d7779f59ef32801fe0763a42b81ccb";
        String archive = version.equals("1.0.3")
                ? "477841342650c589e11c6a0eb6acb2e54ad1748c5efbdf0ba9be088bb6a351a3"
                : "fa39859035833144c445acafc17d707beeb8fe3d10e137e6142975cad667bf7a";
        String expected = "f1178786ac167262595b8402d6f044cedcc83db9c0cca16bb3ecc406ab55972e";
        var fields = List.of("release\trevision\tarchive_sha256\texecutable_sha256\tlicense_sha256",
                String.join("\t",version,revision,archive,binary.sha256(),expected));
        if (!license.sha256().equals(expected) || !Files.readAllLines(marker.path()).equals(fields))
            throw new IOException("Runtime identity mismatch. Rebuild release " + version + " with prepare.py");
        if (!Files.isExecutable(binary.path()))
            throw new VariantScoreAnalysis.Unavailable("Check execute permission for " + binary.path());
        manifest.put("release", version);
        manifest.put("revision", revision);
        manifest.put("archive_sha256", archive);
        manifest.put("binary_sha256", binary.sha256());
        manifest.put("runtime_receipt_sha256", marker.sha256());
        return binary.path();
    }

    static List<Long> counts(Path log, List<SurvivorInput.Summary> files) throws IOException {
        var result = new ArrayList<Long>();
        try (var lines = Files.newBufferedReader(log)) {
            for (String line; (line = lines.readLine()) != null;) {
                if (line.startsWith("merging entries: ")) {
                    long count = Long.parseLong(line.substring("merging entries: ".length()).strip());
                    if (result.size() == files.size() || count < 0 || count > files.get(result.size()).records())
                        throw new IOException("Unexpected upstream count. Inspect merge.log");
                    result.add(count);
                } else if (line.toLowerCase(Locale.ROOT).contains("error") || line.contains("could not open"))
                    throw new IOException("The original parser reported a problem. Inspect merge.log");
            }
        }
        if (result.size() != files.size()) throw new IOException("Incomplete input processing. Inspect merge.log");
        return result;
    }


    private static long merge(Map<String,String> o, Path root, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException, InterruptedException {
        String name = o.getOrDefault("profile","");
        var profile = profile(name);
        boolean p248 = name.equals("p248");
        int timeout = FollowupSupport.integer(o, "timeout", 86400, 1, Integer.MAX_VALUE);
        manifest.put("profile", name);
        manifest.put("merge_settings", String.join(" ",profile.options()));
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        var table = AnalysisFileSupport.input(o,"inputs");
        pins.add(table);
        manifest.put("table_sha256", table.sha256());
        var inputs = sources(table.path(),profile);
        if (!o.containsKey("runtime") || o.get("runtime").isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --runtime for SURVIVOR " + profile.version());
        Path exe = runtime(Path.of(o.get("runtime")).toAbsolutePath(),profile.version(),pins,manifest);
        Path version = root.resolve("version.log");
        execute(List.of(exe.toString()),dir,version,Math.min(timeout,30),true);
        try (var log = Files.newBufferedReader(version)) {
            String program = log.readLine(), v = log.readLine();
            String expected = p248 ? "Version: 1.0.6" : "Version:";
            if (program == null || !program.startsWith("Program: SURVIVOR ") ||
                    v == null || !v.strip().equals(expected))
                throw new IOException("Inconsistent program banner. Inspect version.log and rebuild the runtime");
        }
        if (!profile.order().isEmpty() && !p248)
            warnings.add("P102 final merge settings differ. p102-paper uses distance 10 with strand matching. "
                    + "p102-script uses 100 without strand matching. Selected " + name
                    + ". Placeholder genotypes are not population genotypes.");
        if (p248) warnings.add("Check the prior caller-specific quality filters and common reference. "
                + "Input lengths are checked here. Keep the separate large-variant branch out of this merge.");
        if (name.equals("p102-contigs"))
            warnings.add("WARNING. Diagnostic replay only. The archived support -1 suppresses records on the "
                    + "tested SURVIVOR 1.0.3 Linux build. Do not interpret an empty output as absence of variants "
                    + "or use it for the final merge. Confirm the actual threshold or supply verified contig calls.");
        var stats = new ArrayList<SurvivorInput.Summary>();
        var hashes = new ArrayList<String>();
        var files = new ArrayList<String>();
        for (Source input : inputs) {
            String local = "source" + (files.size()+1) + ".vcf";
            var pin = track(input.path(),pins);
            Path plain = dir.resolve(local);
            stage(pin.path(), plain);
            var summary = SurvivorInput.validate(plain,p248);
            if (summary.outsideLimit() != 0)
                throw new IOException("P248 requires lengths below 20000. Check " + input.label() +
                        " (" + summary.outsideLimit() + " records outside the supported range)");
            stats.add(summary);
            hashes.add(pin.sha256());
            files.add(local);
        }
        Files.writeString(dir.resolve("list.txt"),String.join("\n",files)+"\n");
        var cmd = new ArrayList<>(List.of(exe.toString(),"merge","list.txt"));
        cmd.addAll(profile.options());
        cmd.add("merged.vcf");
        Path log = root.resolve("merge.log");
        execute(cmd,dir,log,timeout,false);
        var parsed = counts(log, stats);
        var result = SurvivorResults.audit(dir.resolve("merged.vcf"),dir.resolve("support.tsv"),
                profile.version(),profile.minSupport(),inputs.stream().map(Source::label).toList());
        if (result.samples().size() != inputs.size())
            throw new IOException("Unexpected number of output sample columns");
        if (stats.stream().map(SurvivorInput.Summary::sample).distinct().count() != inputs.size())
            warnings.add("Repeated sample names. Use the input order and labels in inputs.tsv for support.");
        try (var writer = Files.newBufferedWriter(dir.resolve("inputs.tsv"))) {
            writer.write("index\tlabel\tsource_sample\toutput_sample\trecords\tparsed\tsha256\n");
            for (int i = 0; i < stats.size(); i++) {
                var s = stats.get(i);
                String label = inputs.get(i).label();
                if (parsed.get(i) < s.records())
                    warnings.add(label + " had " + s.records() + " records. SURVIVOR reported " +
                            parsed.get(i) + " after parsing. Check the original size filter and layout.");
                writer.write(String.join("\t", Integer.toString(i+1), label, s.sample(), result.samples().get(i),
                        Long.toString(s.records()), parsed.get(i).toString(), hashes.get(i)) + "\n");
            }
        }
        Files.writeString(dir.resolve("summary.tsv"), "profile\trelease\tinputs\trecords\n" +
                name + "\t" + profile.version() + "\t" + inputs.size() + "\t" + result.records() + "\n");
        for (var pin : pins) verify(pin);
        return result.records();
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
