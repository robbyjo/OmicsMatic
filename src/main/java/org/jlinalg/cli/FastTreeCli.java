/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Run an installed FastTree on an already aligned FASTA and validate its Newick tree. */
final class FastTreeCli {
    private FastTreeCli() {}
    private static final Set<String> KEYS = Set.of("alignment", "type", "model", "version", "executable",
        "seed", "timeout-seconds", "gamma", "out");
    private static final String SETUP = "Install the specified original release or select its executable with --executable.";
    private static final String HELP = """
        fasttree infer --alignment ALIGNED.fa[.gz] --out NEW_DIR
            [--type protein|nucleotide] [--model jtt|lg|wag|jc|gtr] [--gamma] [--seed INTEGER]
            [--version 2.1.10|2.1.11] [--executable PATH] [--timeout-seconds SECONDS]

        Input is a multiple sequence alignment. Protein defaults to JTT; nucleotide defaults to JC.
        All models use the original CAT approximation. --gamma requests the original Gamma20
        likelihood and branch-length rescaling. --seed overrides the original seed only when supplied.
        Choose exact, unique identifiers before whitespace or Newick punctuation.
        The default release is 2.1.11. Programs are resolved from --executable, FASTTREE_EXECUTABLE,
        the private versioned installation, or PATH. The command checks the actual version banner.
        Results include the original tree at results/tree.nwk, results/summary.json, and original.log.
        SKIP3 identifies a missing input or runtime. FAIL2 identifies an invalid or unverified run.
        """;
    private static final Pattern FINISHED = Pattern.compile("Total time: .*? Unique: (\\d+)/(\\d+) Bad splits: (\\d+)/(\\d+).*");
    private static final Pattern GAMMA = Pattern.compile("Gamma\\(20\\) LogLk = (\\S+) alpha = (\\S+) rescaling lengths by (\\S+)");

    record Settings(boolean nucleotide, String model, String version, boolean gamma, Integer seed, int timeout) {
        static Settings from(Map<String,String> opts) throws IOException {
            String type = opts.getOrDefault("type", "protein");
            if (!Set.of("protein","nucleotide").contains(type)) throw new IOException("Choose --type protein or nucleotide.");
            boolean nt = type.equals("nucleotide");
            String model = opts.getOrDefault("model", nt ? "jc" : "jtt").toLowerCase(Locale.ROOT);
            if (!(nt ? Set.of("jc","gtr") : Set.of("jtt","wag","lg")).contains(model))
                throw new IOException("Model " + model + " does not apply to " + type + ".");
            String version = opts.getOrDefault("version","2.1.11");
            if (!Set.of("2.1.10","2.1.11").contains(version)) throw new IOException("Supported releases are 2.1.10 and 2.1.11.");
            Integer seed = opts.containsKey("seed") ? FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE) : null;
            return new Settings(nt, model, version, FollowupSupport.bool(opts,"gamma",false), seed,
                FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE));
        }

        List<String> command(Path executable, Path alignment) {
            var command = new ArrayList<String>();
            command.add(executable.toString());
            if (nucleotide) command.add("-nt");
            if (!model.equals("jc") && !model.equals("jtt")) command.add("-"+model);
            if (gamma) command.add("-gamma");
            if (seed != null) command.addAll(List.of("-seed",seed.toString()));
            command.add(alignment.toString());
            return command;
        }

        String modelText() {
            return switch (model) {
                case "jc" -> "Jukes-Cantor";
                case "gtr" -> "Generalized Time-Reversible";
                case "wag" -> "Whelan-And-Goldman";
                case "lg" -> "Le-Gascuel 2008";
                default -> "Jones-Taylor-Thorton"; // literal spelling in both original releases
            };
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"}) || Arrays.equals(args,new String[]{"infer","--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args.length == 0 || !args[0].equals("infer")) throw new IOException("Use fasttree infer. See fasttree --help.");
            var words = new ArrayList<String>();
            for (int i = 1; i < args.length; i++) {
                words.add(args[i]);
                if (args[i].equals("--gamma") && (i+1 == args.length || args[i+1].startsWith("--"))) words.add("true");
            }
            var opts = FollowupSupport.options(words.toArray(String[]::new), KEYS);
            int[] exit = {2};
            FollowupSupport.externalTransaction(Map.of("out",FollowupSupport.required(opts,"out")),"fasttree-infer",(dest,manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dest,".fasttree-");
                try {
                    infer(opts, work, dest, warnings, manifest);
                    exit[0] = 0;
                } catch (Unavailable missing) {
                    warnings.add("SKIP3. " + missing.getMessage());
                    exit[0] = 3;
                } catch (InterruptedException interrupted) {
                    Thread.currentThread().interrupt();
                    warnings.add("FAIL2. The original process was interrupted. Retry in a new directory.");
                } catch (IOException | RuntimeException failure) {
                    warnings.add("FAIL2. " + failure.getMessage() + " Inspect original.log and check the alignment, version and options.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("options",opts);
                manifest.put("analysis_status",exit[0] == 2 ? "failed" : exit[0] == 3 ? "skipped"
                    : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) {
                    Files.write(dest.resolve("WARNINGS.md"),warnings);
                    warnings.forEach(err::println);
                }
            });
            if (exit[0] == 0) out.println("Wrote the original FastTree tree and checked summary to " + Path.of(opts.get("out"),"results"));
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + " See fasttree --help and use a new output directory.");
            return 2;
        }
    }

    private static void infer(Map<String,String> opts, Path work, Path dest, List<String> warnings,
                              Map<String,Object> manifest) throws IOException, InterruptedException {
        Settings settings = Settings.from(opts);
        Path input = Path.of(FollowupSupport.required(opts,"alignment")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input)) throw new Unavailable("Supply a readable aligned FASTA: " + input);
        Path exe = executable(opts.get("executable"),settings.version());
        String binaryHash = FollowupSupport.hash(exe);
        Path probe = work.resolve("version.txt");
        var probeBuilder = new ProcessBuilder(exe.toString(),"-help").directory(work.toFile()).redirectErrorStream(true).redirectOutput(probe.toFile());
        execute(probeBuilder, Math.min(30,settings.timeout()));
        String banner;
        try (var lines = Files.newBufferedReader(probe)) { banner = lines.readLine(); }
        if (banner == null || !banner.startsWith("FastTree " + settings.version() + " "))
            throw new Unavailable("Requested FastTree " + settings.version() + ", but the executable reported " + banner + ". " + SETUP);
        String sourceHash = FollowupSupport.hash(input);
        Path plain = work.resolve("alignment.fa");
        try (var raw = new BufferedInputStream(Files.newInputStream(input))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            if (gzip) {
                try (var decoded = new GZIPInputStream(raw)) { Files.copy(decoded,plain); }
            } else {
                Files.copy(raw,plain);
            }
        }
        var alignment = FastTreeData.alignment(plain,settings.nucleotide());
        var command = settings.command(exe,plain);
        Path result = Files.createDirectory(work.resolve("result"));
        Path treeFile = result.resolve("tree.nwk");
        Path log = dest.resolve("original.log");
        manifest.put("original_command",command);
        manifest.put("executable_sha256",binaryHash);
        manifest.put("source_alignment_sha256",sourceHash);
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectOutput(treeFile.toFile()).redirectError(log.toFile());
        execute(builder,settings.timeout());
        var tree = FastTreeData.tree(treeFile,alignment);
        var stats = diagnostics(log,settings,alignment.rows(),warnings);
        stats.put("fasttree_banner",banner);
        stats.put("sequence_type",settings.nucleotide() ? "nucleotide" : "protein");
        stats.put("model",settings.model());
        stats.put("seed_override",settings.seed());
        stats.put("gamma_requested",settings.gamma());
        stats.put("taxa",tree.tips()); stats.put("sites",alignment.sites());
        stats.put("nodes",tree.nodes()); stats.put("branch_lengths",tree.branchLengths()); stats.put("internal_supports",tree.supports());
        stats.put("alignment_sha256",alignment.sha256()); stats.put("tree_sha256",tree.sha256());
        if (!sourceHash.equals(FollowupSupport.hash(input)) || !binaryHash.equals(FollowupSupport.hash(exe)))
            throw new IOException("The source alignment or FastTree executable changed during inference.");
        Files.writeString(result.resolve("summary.json"),RegenieRuntime.json(stats)+"\n");
        Files.move(result,dest.resolve("results"));
    }

    private static Map<String,Object> diagnostics(Path path, Settings settings, int rows, List<String> warnings) throws IOException {
        var stats = new LinkedHashMap<String,Object>();
        boolean correctVersion=false, correctModel=false, gammaSeen=false;
        Integer unique=null;
        try (var log=Files.newBufferedReader(path)) {
            for (String line; (line=log.readLine())!=null;) {
                if (line.startsWith("FastTree Version " + settings.version() + " ")) correctVersion=true;
                if (line.equals("ML Model: "+settings.modelText()+", CAT approximation with 20 rate categories")) correctModel=true;
                var done=FINISHED.matcher(line);
                if (done.matches()) {
                    unique=Integer.valueOf(done.group(1));
                    if (Integer.parseInt(done.group(2))!=rows || unique<1 || unique>rows)
                        throw new IOException("FastTree's final sequence counts disagree with the aligned FASTA.");
                    stats.put("unique_sequences",unique);
                    stats.put("bad_splits",Integer.valueOf(done.group(3))); stats.put("evaluated_splits",Integer.valueOf(done.group(4)));
                }
                var gamma=GAMMA.matcher(line);
                if (gamma.matches()) {
                    gammaSeen=true;
                    stats.put("gamma20_log_likelihood",FollowupSupport.finite(gamma.group(1),"Gamma20 likelihood"));
                    stats.put("gamma20_alpha",FollowupSupport.finite(gamma.group(2),"Gamma20 alpha"));
                    stats.put("gamma20_length_scale",FollowupSupport.finite(gamma.group(3),"Gamma20 scale"));
                }
                String message=line.toLowerCase(Locale.ROOT);
                if (message.contains("warning") || message.contains("ignored"))
                    warnings.add("FastTree reported: " + line + " Check the alignment alphabet and original.log.");
            }
        }
        if (!correctVersion || !correctModel || unique==null) throw new IOException("Missing original release, CAT model or final FastTree count.");
        if (settings.gamma() && !gammaSeen && unique>1) throw new IOException("Missing original Gamma20 rescaling on the requested analysis.");
        if (settings.gamma() && !gammaSeen) warnings.add("FastTree did not estimate a Gamma20 scale for this small alignment. Inspect original.log.");
        stats.put("gamma20_estimated",gammaSeen);
        return stats;
    }

    private static Path executable(String explicit, String version) throws IOException {
        String supplied = explicit == null ? System.getenv("FASTTREE_EXECUTABLE") : explicit;
        if (supplied != null && !supplied.isBlank()) {
            Path candidate=Path.of(supplied).toAbsolutePath().normalize();
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toRealPath();
            throw new Unavailable("FastTree is unavailable at " + candidate + ". " + SETUP);
        }
        String program=RegenieRuntime.windows() ? "FastTree.exe" : "FastTree";
        Path installed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","fasttree",version,"bin",program);
        if (Files.isRegularFile(installed) && Files.isExecutable(installed)) return installed.toRealPath();
        for (String directory : System.getenv().getOrDefault("PATH","").split(Pattern.quote(java.io.File.pathSeparator))) {
            for (String name : List.of(program,program.toLowerCase(Locale.ROOT))) {
                Path candidate=Path.of(directory).resolve(name);
                if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toRealPath();
            }
        }
        throw new Unavailable("Could not locate FastTree " + version + ". " + SETUP);
    }

    private static void execute(ProcessBuilder builder, int timeout) throws IOException, InterruptedException {
        builder.environment().put("LC_ALL","C");
        builder.environment().put("OMP_NUM_THREADS","1");
        Process process;
        try { process=builder.start(); }
        catch (IOException failure) { throw new Unavailable("Could not start "+builder.command().get(0)+". "+SETUP+" "+failure.getMessage()); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("FastTree timed out after "+timeout+" seconds.");
            if (process.exitValue()!=0) throw new IOException("Original FastTree exited with code " + process.exitValue() + ".");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().onExit().join();
            }
        }
    }
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) {super(message);}
    }
}
