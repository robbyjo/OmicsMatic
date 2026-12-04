/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

/** Original short-read aligner with versioned parameters from the two Locityper workflows. */
final class StrobealignCli {
    static final String HELP = """
            strobealign --edition 0.11.0|0.13.0 --executable PATH --reference FASTA[.gz]
                        --reads1 READS.fq[.gz] [--reads2 MATES.fq[.gz] | --interleaved true]
                        [--profile standard|locityper-background|locityper-target]
                        [--mean-read-length N] [--threads N] [--timeout SECONDS] --out NEW_DIR
            Supply the rounded mean read length recorded by Locityper for either study profile.
            Target mode maps recruited read ends independently against the supplied haplotypes.
            Background mode uses paired mapping when paired-end reads are supplied.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var o = options(args, Set.of("edition","executable","reference","reads1","reads2","interleaved",
                    "profile","mean-read-length","threads","timeout","out"));
            String edition = required(o,"edition"), profile = o.getOrDefault("profile","standard");
            if (!Set.of("0.11.0","0.13.0").contains(edition)) throw new IOException("Supported editions are 0.11.0 and 0.13.0");
            if (!Set.of("standard","locityper-target","locityper-background").contains(profile)) throw new IOException("Unknown profile " + profile);
            if (!profile.equals("standard")) required(o,"mean-read-length");
            int length = o.containsKey("mean-read-length") ? integer(o,"mean-read-length",0,1,Integer.MAX_VALUE) : 0;
            int threads = integer(o,"threads",2,1,1024), timeout = integer(o,"timeout",3600,1,604800);
            boolean interleaved = bool(o,"interleaved",false);
            if (interleaved && o.containsKey("reads2")) throw new IOException("Use either separate mates or interleaved input");
            int[] status = {0};
            externalTransaction(o,"strobealign",(dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    Map<Path,String> inputs = new LinkedHashMap<>();
                    Path executable = Path.of(required(o,"executable")).toAbsolutePath();
                    if (!Files.isRegularFile(executable) || !Files.isExecutable(executable))
                        throw new MissingRuntime("Strobealign executable unavailable at " + executable);
                    executable = track(executable, inputs);
                    Path version = dir.resolve("version.txt"), log = dir.resolve("mapper.stderr.log");
                    execute(List.of(executable.toString(),"--version"), version, log, 30);
                    String observed = Files.readString(version).strip();
                    if (!observed.equals(edition)) throw new MissingRuntime("Requested version " + edition + ", observed " + observed);
                    Path reference = track(Path.of(required(o,"reference")),inputs);
                    Path first = track(Path.of(required(o,"reads1")),inputs);
                    Path second = o.containsKey("reads2") ? track(Path.of(required(o,"reads2")),inputs) : null;
                    var contigs = StrobealignData.dictionary(reference);
                    Path combined = second != null && !profile.equals("standard") ? work.resolve("reads.fq.gz") : null;
                    long readEnds = StrobealignData.checkReads(first, second, interleaved, combined);
                    var cmd = new ArrayList<>(List.of(executable.toString(),"--no-progress","-t",Integer.toString(threads)));
                    if (length != 0) Collections.addAll(cmd,"-r",Integer.toString(length));
                    configure(cmd,profile,edition,contigs.size());
                    if (!profile.equals("locityper-target") && (interleaved || combined != null)) cmd.add("--interleaved");
                    cmd.add(reference.toString());
                    cmd.add((combined == null ? first : combined).toString());
                    if (second != null && combined == null) cmd.add(second.toString());
                    manifest.put("command",cmd);
                    manifest.put("runtime_edition",edition);
                    manifest.put("input_read_ends",readEnds);
                    Path result = Files.createDirectory(work.resolve("results"));
                    Path sam = result.resolve("alignments.sam");
                    execute(cmd,sam,log,timeout);
                    long mapped = StrobealignData.audit(sam,contigs,readEnds,profile,result,manifest);
                    RegenieRuntime.verify(inputs);
                    var hashes = new LinkedHashMap<String,String>();
                    inputs.forEach((k,v) -> hashes.put(k.toString(),v));
                    manifest.put("input_sha256",hashes);
                    manifest.put("analysis_status", mapped == 0 ? "completed-with-warning" : "completed");
                    if (mapped == 0) {
                        String msg = "WARNING. No primary read ends mapped. Check the reference, read set and chosen profile.";
                        Files.writeString(dir.resolve("WARNINGS.md"),msg + "\n"); err.println(msg);
                    }
                    Files.move(result,dir.resolve("results"));
                } catch (Exception e) {
                    status[0] = e instanceof MissingRuntime ? 3 : 2;
                    manifest.put("analysis_status",status[0] == 3 ? "skipped-dependency-unavailable" : "failed");
                    String action = status[0] == 3 ? "Install the requested edition and pass its executable path with --executable."
                            : "Inspect the inputs, profile and mapper.stderr.log. Retry in a new output directory.";
                    String message = (status[0] == 3 ? "SKIPPED. " : "ERROR. ") + e.getMessage() + "\n" + action;
                    Files.writeString(dir.resolve("WARNINGS.md"),message + "\n"); err.println(message);
                } finally {
                    try (var paths = Files.walk(work)) {
                        for (Path f : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);
                    }
                }
            });
            if (status[0] == 0) out.println("Alignments and flag counts written to " + o.get("out"));
            return status[0];
        } catch (Exception e) { err.println("ERROR. " + e.getMessage() + "\nSee strobealign --help."); return 2; }
    }

    static void configure(List<String> cmd, String profile, String edition, int haplotypes) {
        if (profile.equals("standard")) return;
        Collections.addAll(cmd,"-f","0.001","--eqx");
        boolean legacy = edition.equals("0.11.0");
        if (profile.equals("locityper-background")) {
            Collections.addAll(cmd,"-N","0","-U");
            if (legacy) Collections.addAll(cmd,"-R","0");
        } else {
            long candidates = legacy ? Math.min(30000L,30L * haplotypes) : Math.min(25000L,4L * haplotypes);
            String limit = Long.toString(candidates);
            Collections.addAll(cmd,"-M",limit,"-N",limit,"-S","0.5","-k","15");
            if (!legacy) Collections.addAll(cmd,"-R",Long.toString(Math.max(3,Math.min(25000,4L * haplotypes / 100 + 1))));
        }
    }

    private static Path track(Path path, Map<Path,String> inputs) throws IOException {
        Path real = path.toRealPath();
        if (!Files.isRegularFile(real)) throw new IOException("Expected a file at " + path);
        inputs.put(real,hash(real));
        return real;
    }

    private static final class MissingRuntime extends IOException {
        private static final long serialVersionUID = 1L;
        MissingRuntime(String text) { super(text); }
    }

    private static void execute(List<String> cmd, Path stdout, Path stderr, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(cmd).redirectOutput(stdout.toFile())
                    .redirectError(ProcessBuilder.Redirect.appendTo(stderr.toFile())).start();
        } catch (IOException e) { throw new MissingRuntime("Could not start " + cmd.get(0) + ". " + e.getMessage()); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Strobealign timed out after " + timeout + " seconds");
            if (process.exitValue() != 0) throw new IOException("Strobealign exited with code " + process.exitValue());
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly(); process.waitFor();
            }
        }
    }
}
