/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Executes the original SAINTexpress spectral-count engine for AP-MS. */
final class SaintExpressOriginalCli {
    static final String HELP = """
            saintexpress score-original --interactions FILE --prey FILE --bait FILE --out NEW
              [--frequency 0.5] [--ncounts 100] [--ncontrols 100] [--known-interactions FILE]
              [--binary /path/to/SAINTexpress-spc] [--timeout-seconds 3600]
            Supply tab-delimited headerless interaction (run, bait, prey, spectral count),
            prey (ID, optional length and gene) and bait (run, bait, T or C) files.
            Explicit zero test rows retain bait–prey pairs. Unobserved counts are zero-filled.
            --ncounts uses the highest target replicate counts. --ncontrols uses the highest controls.
            The 3.6.1 engine accepts --frequency but its scoring step omits the frequency mask.
            --known-interactions takes a header and term ID<TAB>space-separated prey IDs per row.
            Outputs include the original 17-column list.txt, original.log and manifest.yaml.
            Configure --binary, SAINTEXPRESS_SPC, or SAINTexpress-spc on PATH. See
            tools/literature/saintexpress/runtime_install.py and docs/literature/saintexpress/ORIGINAL.md.
            """;
    private static final String SETUP = "Install SAINTexpress-spc 3.6.1 with tools/literature/saintexpress/runtime_install.py "
            + "and pass --binary /path/to/SAINTexpress-spc.";
    static final String HEADER = "Bait\tPrey\tPreyGene\tSpec\tSpecSum\tAvgSpec\tNumReplicates\tctrlCounts"
            + "\tAvgP\tMaxP\tTopoAvgP\tTopoMaxP\tSaintScore\tlogOddsScore\tFoldChange\tBFDR\tboosted_by";
    private static final Set<String> UNDEFINED = Set.of("nan","-nan","inf","+inf","-inf");
    private static final int[] PROBABILITIES = {8,9,10,11,12,15};

    private SaintExpressOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help","--help","-h").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("interactions","prey","bait","out","frequency",
                    "ncounts","ncontrols","known-interactions","binary","timeout-seconds"));
            return VariantScoreAnalysis.execute("saintexpress","score-original",opts,out,err,
                    (work,manifest,warnings) -> score(opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See saintexpress score-original --help.");
            return 2;
        }
    }

    private static Path input(Map<String,String> options, String name) throws IOException {
        Path p = Path.of(FollowupSupport.required(options,name)).toAbsolutePath().normalize();
        if (Files.notExists(p)) throw new java.nio.file.NoSuchFileException("Missing --" + name + " file " + p);
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new IOException("Unreadable --" + name + " file " + p);
        return p;
    }

    private static void score(Map<String,String> opts, Path work, Map<String,Object> manifest,
                              List<String> warnings) throws Exception {
        double frequency = Double.parseDouble(opts.getOrDefault("frequency","0.5"));
        if (!(frequency > 0 && frequency < 1)) throw new IOException("--frequency must be finite and strictly between zero and one");
        int counts = FollowupSupport.integer(opts,"ncounts",100,1,Integer.MAX_VALUE);
        int controls = FollowupSupport.integer(opts,"ncontrols",100,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        Path interactions = input(opts,"interactions"), prey = input(opts,"prey"), bait = input(opts,"bait");
        var data = SaintExpressNativeInputs.read(interactions,prey,bait);
        var pairs = new HashSet<String>();
        for (var pair : data.pairs()) pairs.add(pair.bait() + "\t" + data.preyIds().get(pair.preyIndex()));
        if (data.repeatedCells() > 0) warnings.add("Repeated run/prey entries: " + data.repeatedCells()
                + ". SAINTexpress uses the final count for each repeated cell.");
        Path known = opts.containsKey("known-interactions") ? input(opts,"known-interactions") : null;
        var hashes = new LinkedHashMap<String,String>();
        hashes.put("interactions",FollowupSupport.hash(interactions));
        hashes.put("prey",FollowupSupport.hash(prey));
        hashes.put("bait",FollowupSupport.hash(bait));
        if (known != null) {
            validateTerms(known);
            hashes.put("known_interactions",FollowupSupport.hash(known));
        }
        manifest.put("input_sha256",hashes);
        manifest.put("frequency",frequency);
        if (frequency != 0.5) warnings.add("SAINTexpress 3.6.1 accepts --frequency, but its scoring step omits the frequency mask.");
        manifest.put("ncounts",counts);
        manifest.put("ncontrols",controls);
        String binary = FollowupSupport.executable(opts.getOrDefault("binary",
                System.getenv().getOrDefault("SAINTEXPRESS_SPC","SAINTexpress-spc")));
        Path log = work.getParent().resolve("original.log");
        Path probe = work.getParent().resolve("original-version.txt");
        int probeExit = invoke(List.of(binary,"--version","--help"),work,probe,Math.min(timeout,60));
        String identity = Files.readString(probe);
        if (probeExit != 0 || !identity.lines().anyMatch("SAINT express version 3.6.1"::equals)
                || !identity.contains("USAGE: SAINTexpress-spc ")) {
            throw new VariantScoreAnalysis.Unavailable("Expected the spectral-count engine SAINTexpress-spc 3.6.1. "
                    + "See original-version.txt. " + SETUP);
        }
        manifest.put("original_version","3.6.1");
        manifest.put("original_engine","SAINTexpress-spc");
        if (Files.isRegularFile(Path.of(binary))) manifest.put("binary_sha256",FollowupSupport.hash(Path.of(binary)));
        List<String> command = new ArrayList<>(List.of(binary,"--frequency",Double.toString(frequency),
                "--ncounts",Integer.toString(counts),"--ncontrols",Integer.toString(controls),
                interactions.toString(),prey.toString(),bait.toString()));
        if (known != null) command.add(known.toString());
        int exit = invoke(command,work,log,timeout);
        if (exit != 0) throw new IOException("SAINTexpress-spc returned exit " + exit
                + ". Inspect original.log and check the run, bait and prey identifiers");
        Path output = work.resolve("list.txt");
        if (!Files.isRegularFile(output)) throw new IOException("SAINTexpress-spc produced no list.txt. Inspect original.log");
        manifest.put("scored_bait_prey_pairs",pairs.size());
        int undefined = validateResults(output,pairs);
        manifest.put("nonfinite_probability_rows",undefined);
        if (undefined > 0) warnings.add("SAINTexpress returned undefined probabilities for " + undefined
                + " rows. Review the original rows, spectral counts and controls before filtering by BFDR.");
    }

    private static void validateTerms(Path file) throws IOException {
        try (var in = Files.newBufferedReader(file)) {
            if (in.readLine() == null) throw new IOException("Empty --known-interactions file");
            String line;
            int row = 1;
            while ((line = in.readLine()) != null) {
                row++;
                String[] fields = line.split("\t",-1);
                if (fields.length < 2 || fields[0].isBlank() || fields[1].isBlank())
                    throw new IOException("--known-interactions row " + row + " needs a term ID, a tab and a space-separated prey list");
            }
            if (row == 1) throw new IOException("--known-interactions has a header but no term memberships");
        }
    }

    private static int invoke(List<String> command, Path work, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Could not start " + command.get(0) + ". " + SETUP);
        }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("SAINTexpress exceeded --timeout-seconds. Review the input dimensions and retry with a larger timeout");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    static int validateResults(Path file, Set<String> pending) throws IOException {
        int undefined = 0;
        try (var input = Files.newBufferedReader(file)) {
            if (!HEADER.equals(input.readLine())) throw new IOException("Unrecognized SAINTexpress list.txt column names");
            String line;
            while ((line = input.readLine()) != null) {
                String[] fields = line.split("\t",-1);
                if (fields.length != 17 || !pending.remove(fields[0] + "\t" + fields[1]))
                    throw new IOException("Unexpected, repeated, or incomplete bait–prey row in list.txt");
                boolean nonfinite = false;
                for (int col : PROBABILITIES) {
                    if (UNDEFINED.contains(fields[col].toLowerCase(java.util.Locale.ROOT))) {
                        nonfinite = true;
                    } else {
                        double value = Double.parseDouble(fields[col]);
                        if (!Double.isFinite(value) || value < 0 || value > 1)
                            throw new IOException("Invalid probability in SAINTexpress list.txt, column " + (col+1));
                    }
                }
                if (nonfinite) undefined++;
            }
        }
        if (!pending.isEmpty()) throw new IOException("SAINTexpress list.txt omitted " + pending.size() + " expected bait–prey pairs");
        return undefined;
    }
}
