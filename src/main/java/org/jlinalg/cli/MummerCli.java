/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Run the published plant assembly comparisons with pinned MUMmer 4 releases. */
public final class MummerCli {
    private MummerCli() {}

    private static final String HELP = """
            mummer align --profile NAME --reference REF.fa --query QRY.fa --runtime DIR --out NEW
              [--threads N] [--timeout SECONDS]  Defaults to 1 thread and 86400 seconds per step.
              P102 profiles on MUMmer 4.0.0beta2
                p102-anchor, p102-collinearity, p102-centromere, p102-paper and p102-script
              P248 profile on MUMmer 4.0.0
                p248 for the cucumber comparison with the authors' optional one-to-one filter
              Use one assembly pair. The reference and query must be distinct plain or gzip FASTA files.
              Choose an output parent without spaces. See docs/literature/mummer.md.
              SKIP3 restore inputs or run docs/literature/mummer/prepare.py where permitted.
              FAIL2 check options, files and logs. NO_RESULT means no selected alignments.
              Read WARNINGS.md and analysis-status.json before using the output.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && "align".equals(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!args[0].equals("align")) throw new IllegalArgumentException("Expected mummer align");
            String tool = "mummer";
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                    "reference", "query", "threads", "profile", "runtime", "out", "timeout"));
            FollowupSupport.externalTransaction(options, "mummer " + args[0], (root, manifest) -> {
                String status;
                manifest.put("required_tool", tool);
                Path dir = Files.createDirectory(root.resolve("run"));
                try {
                    long count = align(options, root, dir, manifest, warnings);
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0)
                        warnings.add("NO_RESULT. No selected alignments. Check the input pair, thresholds and raw counts in summary.tsv.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Run docs/literature/mummer/prepare.py for " + tool + " and check file paths. " :
                            "FAIL2. Check the " + tool + " version, input layout and options. ") + message(ex) +
                            ". See mummer --help and retry in a new directory.");
                }
                if (code[0] == 0)
                    for (String name : List.of("alignments.delta","selected.delta","alignments.coords",
                            "guide.coords","summary.tsv"))
                        if (Files.exists(dir.resolve(name))) Files.move(dir.resolve(name), root.resolve(name));
                FollowupSupport.removeTree(dir);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# mummer — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. " + message(ex) + ". See mummer --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("File changed during alignment");
    }


    record Profile(String version, List<String> nucmer, List<String> filter) {}
    private static final String BETA = "4.0.0beta2";
    private static final String STABLE = "4.0.0";
    private static final List<String> CONTIG = List.of("--mum","--noextend","-L","1000");
    private static final List<String> PROGRAMS = List.of("nucmer","delta-filter","show-coords");
    private static final String LICENSE = "bfa1e6460e4086c49f80a22ee90305e11461c77983c20f2beaa480953a66fa05";

    static Profile profile(String name) throws IOException {
        return switch (name) {
            case "p102-anchor", "p102-centromere" -> new Profile(BETA, List.of(), List.of());
            case "p102-collinearity" -> new Profile(BETA, List.of("-c","100","-L","1000"), List.of());
            case "p102-paper" -> new Profile(BETA, CONTIG, List.of("-1","-l","50","-i","95"));
            case "p102-script" -> new Profile(BETA, CONTIG, List.of("-1","-i","95"));
            case "p248" -> new Profile(STABLE, List.of("--mum","-c","100","-l","50","-g","500"), List.of("-1"));
            default -> throw new IOException("Choose p102-anchor, p102-collinearity, p102-centromere, "
                    + "p102-paper, p102-script or p248");
        };
    }

    static void runtime(Path home, String version, List<AnalysisFileSupport.Pin> pins,
                        Map<String,Object> manifest) throws IOException {
        var marker = AnalysisFileSupport.Pin.read(home.resolve("runtime.tsv"));
        var license = AnalysisFileSupport.Pin.read(home.resolve("LICENSE.md"));
        pins.add(marker);
        pins.add(license);
        String archive = version.equals(BETA)
                ? "cece76e418bf9c294f348972e5b23a0230beeba7fd7d042d5584ce075ccd1b93"
                : "4490f261fedea08c103689e2de709254d72de9e59265dd57d7516b4449d90c75";
        var fields = new ArrayList<>(List.of(version,archive,LICENSE));
        for (String name : PROGRAMS) {
            var tool = AnalysisFileSupport.Pin.read(home.resolve(name));
            pins.add(tool);
            fields.add(tool.sha256());
            manifest.put(name + "_sha256", tool.sha256());
            if (!Files.isExecutable(tool.path()))
                throw new VariantScoreAnalysis.Unavailable("Check execute permission on " + tool.path());
        }
        var expected = List.of("version\tarchive_sha256\tlicense_sha256\tnucmer_sha256\tdelta_filter_sha256\tshow_coords_sha256",
                String.join("\t", fields));
        if (!license.sha256().equals(LICENSE) || !Files.readAllLines(marker.path()).equals(expected))
            throw new IOException("Runtime identity mismatch. Rebuild " + version + " with prepare.py");
        manifest.put("version",version);
        manifest.put("archive_sha256",archive);
        manifest.put("runtime_receipt_sha256",marker.sha256());
    }

    static void coordinates(Path path, boolean directions, long expected, Map<String,Long> refs,
                            Map<String,Long> queries) throws IOException {
        long count = 0;
        try (var file = new RandomAccessFile(path.toFile(),"r")) {
            if (file.length() > 0) {
                file.seek(file.length()-1);
                if (file.read() != '\n') throw new IOException("Truncated show-coords output");
            }
        }
        try (var reader = Files.newBufferedReader(path)) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                count++;
                if (f.length != (directions ? 11 : 9))
                    throw new IOException("Incorrect show-coords width at row " + count);
                long a = Long.parseLong(f[0]), b = Long.parseLong(f[1]);
                long c = Long.parseLong(f[2]), d = Long.parseLong(f[3]);
                double identity = Double.parseDouble(f[6]);
                if (a < 1 || b < a || b > refs.getOrDefault(f[f.length-2],0L)
                        || Math.min(c,d) < 1 || Math.max(c,d) > queries.getOrDefault(f[f.length-1],0L)
                        || b-a+1 != Long.parseLong(f[4]) || Math.abs(d-c)+1 != Long.parseLong(f[5])
                        || !Double.isFinite(identity) || identity < 0 || identity > 100
                        || directions && (!"1".equals(f[7]) || !(d < c ? "-1" : "1").equals(f[8])))
                    throw new IOException("Invalid show-coords interval, identity or strand at row " + count);
            }
        } catch (NumberFormatException ex) {
            throw new IOException("Malformed numeric show-coords field at row " + count,ex);
        }
        if (count != expected) throw new IOException("Expected " + expected + " coordinate rows, found " + count);
    }

    private static void provenance(String name, List<String> warnings) {
        if (name.equals("p248")) {
            warnings.add("P248 reports MUMmer 4.0. This profile pins 4.0.0. The optional one-to-one filter "
                    + "and guide.coords follow the authors' guide. Its nine fields omit directions. "
                    + "Use alignments.coords for the eleven fields. This command does not run SyRI or call variants.");
        } else {
            if (!name.equals("p102-anchor"))
                warnings.add("P102 reports 4.0.0beta2 for scaffold anchoring. Its use here is an assumption.");
            if (name.equals("p102-anchor") || name.equals("p102-centromere"))
                warnings.add("P102 did not specify the alignment options for this step. Using NUCmer defaults "
                        + "apart from the thread count and output prefix. Confirm before interpreting alignments.");
            if (name.equals("p102-paper") || name.equals("p102-script"))
                warnings.add("P102 paper and script differ. The paper includes delta-filter -l 50. "
                        + "The script omits it. Selected " + name + ". Check the profile before using selected.delta.");
        }
        warnings.add("Delta headers name temporary FASTA copies. For programs that reopen those files, "
                + "supply the same input assemblies explicitly. See the input hashes in manifest.yaml.");
    }

    private static long align(Map<String,String> o, Path root, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException, InterruptedException {
        String name = o.getOrDefault("profile","");
        Profile profile = profile(name);
        int timeout = FollowupSupport.integer(o,"timeout",86400,1,Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(o,"threads",1,1,128);
        if (dir.toRealPath().toString().chars().anyMatch(Character::isWhitespace))
            throw new IOException("Choose an output parent without whitespace for delta headers");
        manifest.put("profile",name);
        var ref = AnalysisFileSupport.input(o,"reference");
        var query = AnalysisFileSupport.input(o,"query");
        if (Files.isSameFile(ref.path(),query.path()))
            throw new IOException("Supply separate reference and query FASTA files");
        if (!o.containsKey("runtime") || o.get("runtime").isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --runtime for MUMmer " + profile.version());
        var pins = new ArrayList<>(List.of(ref,query));
        Path home = Path.of(o.get("runtime")).toAbsolutePath().normalize();
        runtime(home,profile.version(),pins,manifest);
        Path banner = root.resolve("version.log");
        execute(List.of(home.resolve("nucmer").toString(),"--version"),dir,banner,null,Math.min(30,timeout),true);
        if (!profile.version().equals(Files.readString(banner).strip()))
            throw new IOException("Inconsistent NUCmer version. Inspect version.log and rebuild the runtime");
        provenance(name,warnings);
        manifest.put("reference_sha256",ref.sha256());
        manifest.put("query_sha256",query.sha256());
        var refs = MummerFasta.stage(ref.path(),dir.resolve("reference.fa"));
        var queries = MummerFasta.stage(query.path(),dir.resolve("query.fa"));

        var cmd = new ArrayList<>(List.of(home.resolve("nucmer").toString()));
        cmd.addAll(profile.nucmer());
        cmd.addAll(List.of("-t",Integer.toString(threads),"-p","alignments","reference.fa","query.fa"));
        manifest.put("nucmer_argv",cmd);
        execute(cmd,dir,root.resolve("nucmer.log"),null,timeout,false);
        Path chosen = dir.resolve("alignments.delta");
        var raw = MummerDelta.validate(chosen,refs,queries);
        var selected = raw;
        if (!profile.filter().isEmpty()) {
            var filter = new ArrayList<>(List.of(home.resolve("delta-filter").toString()));
            filter.addAll(profile.filter());
            filter.add("alignments.delta");
            manifest.put("filter_argv",filter);
            chosen = dir.resolve("selected.delta");
            execute(filter,dir,root.resolve("delta-filter.log"),chosen,timeout,false);
            selected = MummerDelta.validate(chosen,refs,queries);
            if (selected.alignments() > raw.alignments() || selected.pairs() > raw.pairs())
                throw new IOException("Filtered delta exceeds raw alignment count");
        }
        String input = chosen.getFileName().toString();
        String coords = home.resolve("show-coords").toString();
        var oriented = List.of(coords,"-THrd",input);
        manifest.put("coordinates_argv",oriented);
        Path directions = dir.resolve("alignments.coords");
        execute(oriented,dir,root.resolve("show-coords.log"),directions,timeout,false);
        coordinates(directions,true,selected.alignments(),refs,queries);
        if (name.equals("p248")) {
            var original = List.of(coords,"-T","-H",input);
            manifest.put("guide_argv",original);
            Path guide = dir.resolve("guide.coords");
            execute(original,dir,root.resolve("guide.log"),guide,timeout,false);
            coordinates(guide,false,selected.alignments(),refs,queries);
        }
        Files.writeString(dir.resolve("summary.tsv"), "profile\tversion\tthreads\treference_contigs\tquery_contigs"
                + "\traw_alignments\traw_pairs\tselected_alignments\tselected_pairs\tcoordinate_input\n"
                + name + "\t" + profile.version() + "\t" + threads + "\t" + refs.size() + "\t" + queries.size()
                + "\t" + raw.alignments() + "\t" + raw.pairs() + "\t" + selected.alignments() + "\t"
                + selected.pairs() + "\t" + input + "\n");
        for (var pin : pins) verify(pin);
        return selected.alignments();
    }

    private static void execute(List<String> cmd, Path dir, Path log, Path stdout,
                                int seconds, boolean prerequisite) throws IOException, InterruptedException {
        var builder = new ProcessBuilder(cmd).directory(dir.toFile());
        if (stdout == null) builder.redirectErrorStream(true).redirectOutput(log.toFile());
        else builder.redirectError(log.toFile()).redirectOutput(stdout.toFile());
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
