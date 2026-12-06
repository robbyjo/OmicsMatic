/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.jlinalg.assembly.HifiasmYak;

final class YakCli {
    private YakCli() {}
    static final String HELP = """
        yak count | count-original --reads FASTA_OR_FASTQ [--recount-reads SECOND_PASS]
            [--k 31 --prefix-bits 10 --bloom-bits 0 --bloom-hashes 4] --out NEW
        yak trioeval | trioeval-original --paternal FATHER.yak --maternal MOTHER.yak --assembly FASTA_OR_FASTQ
            [--min-count 2 --mid-count 5 --min-streak 2 --errors false --fragments true] --out NEW
        Gzip and multiline inputs are supported. count writes counts.yak. trioeval writes trioeval.tsv.
        --bloom-bits is the base-2 exponent of the filter size in bits. A positive value uses two passes.
        --recount-reads supplies the second pass, which otherwise rereads the original input.
        Original commands use --executable PATH or YAK_EXECUTABLE, with optional --threads N and --timeout-seconds N.
        count-original accepts Yak 0.1-r56 or 0.1-r66-dirty; trioeval-original uses 0.1-r66-dirty.
        """;
    private static final Set<String> COUNT = Set.of("reads","recount-reads","k","prefix-bits","bloom-bits","bloom-hashes");
    private static final Set<String> TRIO = Set.of("paternal","maternal","assembly","min-count","mid-count","min-streak","errors","fragments");

    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String reason) { super(reason); }
    }

    private static Path file(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
    }

    private static Map<String,String> hashes(Map<String,String> opts, boolean count) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        List<String> keys = count ? List.of("reads") : List.of("paternal","maternal","assembly");
        var all = new ArrayList<>(keys);
        if (opts.containsKey("recount-reads")) all.add("recount-reads");
        for (String key : all) {
            Path path = file(opts, key);
            if (!Files.exists(path)) throw new Missing("Supply --" + key + " at " + path);
            if (!Files.isRegularFile(path)) throw new IOException("Expected a regular file for --" + key);
            hashes.put(key, FollowupSupport.hash(path));
        }
        return hashes;
    }

    private static void child(List<String> cmd, Path output, Path diagnostics, int timeout) throws Exception {
        Process p;
        try {
            p = new ProcessBuilder(cmd).redirectOutput(output.toFile()).redirectError(diagnostics.toFile()).start();
        } catch (IOException e) {
            throw new Missing("Cannot start Yak. Install it and set --executable or YAK_EXECUTABLE. " + e.getMessage());
        }
        try {
            p.getOutputStream().close();
            if (timeout > 0 && !p.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Yak exceeded --timeout-seconds. Check memory, input sizes and runtime budget.");
            if (p.waitFor() != 0) throw new IOException("Yak exited " + p.exitValue() + ". Inspect " + diagnostics.getFileName());
        } finally {
            if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().onExit().join();
            }
        }
    }

    private static void original(boolean count, Map<String,String> opts, List<String> args,
                                 Path stage, Map<String,Object> manifest) throws Exception {
        String exe = FollowupSupport.executable(opts.getOrDefault("executable", System.getenv().getOrDefault("YAK_EXECUTABLE","yak")));
        int timeout = opts.containsKey("timeout-seconds") ? FollowupSupport.integer(opts,"timeout-seconds",1,1,Integer.MAX_VALUE) : 0;
        Path versionFile = stage.resolve("yak-version.txt");
        child(List.of(exe,"version"), versionFile, stage.resolve("yak-version.stderr"), timeout > 0 ? timeout : 30);
        String version = Files.readString(versionFile).strip();
        if (!version.equals("0.1-r66-dirty") && !(count && version.equals("0.1-r56")))
            throw new Missing("This command requires Yak " + (count ? "0.1-r56 or " : "") + "0.1-r66-dirty. Detected " + version);
        var command = new ArrayList<>(List.of(exe, count ? "count" : "trioeval"));
        command.addAll(args);
        manifest.put("upstream_version", version);
        manifest.put("upstream_command", command);
        child(command, stage.resolve(count ? "yak-stdout.log" : "trioeval.tsv"), stage.resolve("yak-stderr.log"), timeout);
    }

    private static void add(List<String> args, String option, int value) {
        args.add(option);
        args.add(Integer.toString(value));
    }

    private static String count(Map<String,String> opts, Path stage, Map<String,Object> info, boolean external) throws Exception {
        int k = FollowupSupport.integer(opts,"k",31,1,63);
        int prefix = FollowupSupport.integer(opts,"prefix-bits",10,10,20);
        int bloom = FollowupSupport.integer(opts,"bloom-bits",0,0,55);
        int hashes = FollowupSupport.integer(opts,"bloom-hashes",4,1,512);
        Path reads = file(opts,"reads");
        Path second = opts.containsKey("recount-reads") ? file(opts,"recount-reads") : null;
        if (second != null && bloom == 0) throw new IOException("--recount-reads needs a positive --bloom-bits");
        Path result = stage.resolve("counts.yak");
        if (external) {
            // kseq can stop quietly at a truncated quality record. Validate both passes before starting it.
            YakSequences.read(reads, (name, seq) -> {});
            if (second != null && !second.equals(reads)) YakSequences.read(second, (name, seq) -> {});
            var args = new ArrayList<String>();
            add(args,"-k",k); add(args,"-p",prefix); add(args,"-b",bloom); add(args,"-H",hashes);
            add(args,"-t",FollowupSupport.integer(opts,"threads",4,1,Integer.MAX_VALUE));
            args.addAll(List.of("-o",result.toString(),reads.toString()));
            if (second != null) args.add(second.toString());
            original(true,opts,args,stage,info);
        } else {
            new YakDatabase(k,prefix).count(reads,second,bloom,hashes,result);
        }
        HifiasmYak.Inspection db = YakDatabase.inspect(result, null);
        if (db.k() != k || db.prefixBits() != prefix) throw new IOException("Output YAK2 header differs from requested settings");
        info.put("distinct_hashes",db.entries());
        info.put("count_histogram_0_to_1023",db.countHistogram());
        String message = k > 31 ? "Yak uses a non-invertible hash when k exceeds 31. Counts can include collisions.\n" : "";
        if (db.entries() == 0) message += "No k-mers were retained. Check read lengths, sequence coverage and Bloom settings.\n";
        return message;
    }

    private static String trio(Map<String,String> opts, Path stage, Map<String,Object> info, boolean external) throws Exception {
        Path paternal = file(opts,"paternal"), maternal = file(opts,"maternal"), assembly = file(opts,"assembly");
        int min = FollowupSupport.integer(opts,"min-count",2,0,1023);
        int mid = FollowupSupport.integer(opts,"mid-count",5,min,1023);
        int streak = FollowupSupport.integer(opts,"min-streak",2,1,Integer.MAX_VALUE);
        boolean errors = FollowupSupport.bool(opts,"errors",false), fragments = FollowupSupport.bool(opts,"fragments",true);
        Path report = stage.resolve("trioeval.tsv");
        if (external) {
            YakSequences.read(assembly, (name, seq) -> {});
            var p = YakDatabase.inspect(paternal, null);
            var m = YakDatabase.inspect(maternal, null);
            if (p.k() != m.k() || p.prefixBits() != m.prefixBits()) throw new IOException("Parental YAK2 k and prefix must agree");
            var args = new ArrayList<String>();
            add(args,"-c",min); add(args,"-d",mid); add(args,"-n",streak);
            add(args,"-t",FollowupSupport.integer(opts,"threads",1,1,Integer.MAX_VALUE));
            if (errors) args.add("-e");
            if (!fragments) args.add("-F");
            args.addAll(List.of(paternal.toString(),maternal.toString(),assembly.toString()));
            original(false,opts,args,stage,info);
        } else {
            var parents = YakDatabase.parents(paternal,maternal,min,mid);
            YakTrioEval.evaluate(assembly,parents.k(),streak,errors,fragments,parents::flags,report);
        }
        var totals = new LinkedHashMap<String,List<String>>();
        try (var in = Files.newBufferedReader(report)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (!line.startsWith("W\t") && !line.startsWith("H\t") && !line.startsWith("N\t")) continue;
                String[] fields = line.split("\t",-1);
                if (fields.length != 4 || totals.put(fields[0],List.of(fields[1],fields[2],fields[3])) != null)
                    throw new IOException("Malformed Yak aggregate record");
            }
        }
        if (!totals.keySet().equals(Set.of("W","H","N"))) throw new IOException("Incomplete Yak trioevaluation report");
        info.put("raw_aggregate_fields",totals);
        if (totals.get("W").get(1).equals("0") || totals.get("H").get(1).equals("0"))
            return "A phasing-error denominator is zero. Its rate is undefined. Check parent identity, marker coverage and thresholds.\n";
        return "";
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","-h","help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            String op = args[0];
            if (!Set.of("count","count-original","trioeval","trioeval-original").contains(op)) throw new IllegalArgumentException("Unknown Yak operation " + op);
            boolean count = op.startsWith("count"), external = op.endsWith("-original");
            var keys = new HashSet<>(count ? COUNT : TRIO);
            keys.add("out");
            if (external) keys.addAll(Set.of("executable","threads","timeout-seconds"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"yak-" + op,(stage,info) -> {
                String message;
                try {
                    var before = hashes(opts,count);
                    info.put("scientific_input_sha256",before);
                    message = count ? count(opts,stage,info,external) : trio(opts,stage,info,external);
                    if (!before.equals(hashes(opts,count))) throw new IOException("An input changed during analysis");
                } catch (Missing unavailable) {
                    code[0] = 3;
                    message = "SKIP3. " + unavailable.getMessage() + ". Retry in a new output directory.\n";
                } catch (Exception failure) {
                    code[0] = 2;
                    message = "FAIL2. " + failure.getMessage() + ". Check the inputs and options and retry in a new output directory.\n";
                }
                if (code[0] != 0) Files.deleteIfExists(stage.resolve(count ? "counts.yak" : "trioeval.tsv"));
                String status = switch (code[0]) { case 3 -> "skipped"; case 2 -> "failed"; default -> message.isEmpty() ? "completed" : "completed-with-warnings"; };
                info.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!message.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# Yak " + status + "\n\n" + message);
            });
            Path warnings = file(opts,"out").resolve("WARNINGS.md");
            if (Files.exists(warnings)) err.print(Files.readString(warnings));
            if (code[0] == 0) out.println("Wrote Yak results to " + opts.get("out"));
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". Use yak --help and choose a new output directory.");
            return 2;
        }
    }
}
