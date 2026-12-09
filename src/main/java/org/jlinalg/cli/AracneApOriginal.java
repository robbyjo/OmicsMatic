/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Process adapter for the independently installed April 2016 ARACNe-AP release. */
final class AracneApOriginal {
    private AracneApOriginal() {}
    private static final String SHA = "7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1";
    private static final String SETUP = "Supply your own authorized 2016-04-01 SourceForge Aracne.jar with --jar or ARACNE_AP_JAR, and Java 8 with --java8 or ARACNE_AP_JAVA8. See docs/literature/aracne/ORIGINAL.md";
    private static final String HELP = """
            aracne-ap infer-original --expression FILE --regulators FILE --out NEW [--no-dpi]
            aracne-ap network-original --expression FILE --regulators FILE --out NEW [--bootstraps 100] [--no-dpi] [--no-bonferroni]
              --jar FILE --java8 PATH  Private, self-supplied original release and Java 8 executable
              --pvalue P --seed N     MI calibration significance (default 1e-8), first seed (default 1)
              --threads N --heap-mb N --timeout-seconds N   Defaults: 1 thread, 1024 MiB, 86400 seconds total
              --calibration FILE     Optional upstream miThreshold file for this p-value and sample count
            The single-network operation disables resampling. The multi-bootstrap operation runs each seed once
            then consolidates. network.tsv contains Regulator, Target, MI and (after consolidation) pvalue.
            """;

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        boolean multi = operation.equals("network-original");
        if (!multi && !operation.equals("infer-original")) { err.println("Unknown ARACNe-AP original operation " + operation); return 2; }
        if (args.length == 0 || (args.length == 1 && Set.of("help","-h","--help").contains(args[0]))) { out.print(HELP); return 0; }
        try {
            Set<String> allowed = new HashSet<>(Set.of("jar", "java8", "expression", "regulators", "out", "pvalue", "seed",
                    "threads", "heap-mb", "timeout-seconds", "no-dpi", "calibration"));
            if (multi) allowed.addAll(Set.of("bootstraps", "no-bonferroni"));
            List<String> expanded = new ArrayList<>();
            for (String arg : args) {
                expanded.add(arg);
                if (arg.equals("--no-dpi") || arg.equals("--no-bonferroni")) expanded.add("true");
            }
            var options = FollowupSupport.options(expanded.toArray(String[]::new), allowed);
            return VariantScoreAnalysis.execute("aracne-ap", operation, options, out, err,
                (dir, manifest, warnings) -> execute(multi, options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See aracne-ap " + operation + " --help."); return 2;
        }
    }

    private static Path requiredFile(Map<String,String> options, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " file " + p);
        return p;
    }

    private record Panel(int samples, Set<String> genes, Set<String> regulators) {}
    private static Panel inspect(Path expression, Path regulatorFile, List<String> warnings) throws IOException {
        var x = ViperActivityInput.expression(expression);
        if (x.samples().size() < 2 || x.genes().size() < 2) throw new IOException("Supply at least two measured genes and two samples");
        for (double[] row : x.values()) for (double value : row)
            if (!Double.isFinite(value)) throw new IOException("Original ARACNe-AP requires a finite expression matrix");
        var genes = new HashSet<>(x.genes());
        var regs = AracneApCli.regulators(regulatorFile);
        int count = regs.size();
        regs.retainAll(genes);
        if (regs.isEmpty()) throw new IOException("No regulator matches an expression gene");
        if (regs.size() != count) warnings.add((count - regs.size()) + " regulator IDs have no expression row and were excluded by the original release.");
        return new Panel(x.samples().size(), genes, regs);
    }

    private static void execute(boolean multi, Map<String,String> o, Path work, Map<String,Object> m, List<String> warnings) throws Exception {
        String runtime = o.getOrDefault("jar", System.getenv("ARACNE_AP_JAR"));
        if (runtime == null || runtime.isBlank()) throw new VariantScoreAnalysis.Unavailable(SETUP);
        Path jar = Path.of(runtime).toAbsolutePath().normalize();
        if (!Files.isRegularFile(jar) || !SHA.equals(FollowupSupport.hash(jar)))
            throw new VariantScoreAnalysis.Unavailable("The requested JAR is missing or differs from the verified release. " + SETUP);
        String java = FollowupSupport.executable(o.getOrDefault("java8", Optional.ofNullable(System.getenv("ARACNE_AP_JAVA8")).orElse("java")));
        Path expression = requiredFile(o, "expression"), regulators = requiredFile(o, "regulators");
        if (expression.toString().endsWith(".gz") || regulators.toString().endsWith(".gz"))
            throw new IOException("Decompress expression and regulator inputs to plain text for the 2016 executable");
        String exprHash = FollowupSupport.hash(expression), regHash = FollowupSupport.hash(regulators);
        var panel = inspect(expression, regulators, warnings);
        int n = multi ? FollowupSupport.integer(o,"bootstraps",100,2,1000000) : 1;
        int seed = FollowupSupport.integer(o,"seed",1,Integer.MIN_VALUE,Integer.MAX_VALUE);
        if ((long) seed + n - 1 > Integer.MAX_VALUE) throw new IOException("Final bootstrap seed exceeds the supported integer range");
        int threads = FollowupSupport.integer(o,"threads",1,1,65536);
        int heap = FollowupSupport.integer(o,"heap-mb",1024,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
        double p = FollowupSupport.number(o, "pvalue", 1e-8);
        if (!(p > 0 && p < 1)) throw new IOException("--pvalue must be strictly between 0 and 1");
        long deadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(timeout);
        m.put("original_release", "SourceForge 2016-04-01"); m.put("original_jar_sha256", SHA);
        m.put("expression_sha256", exprHash); m.put("regulators_sha256", regHash);
        m.put("samples", panel.samples()); m.put("genes", panel.genes().size()); m.put("matched_regulators", panel.regulators().size());
        m.put("first_seed", seed); m.put("pvalue", p); m.put("dpi", !o.containsKey("no-dpi"));
        m.put("bootstraps", multi ? n : 0); m.put("threads", threads);
        if (multi) m.put("bonferroni", !o.containsKey("no-bonferroni"));
        Path raw = Files.createDirectory(work.resolve("upstream"));
        Path javaLog = raw.resolve("java-version.log");
        launch(List.of(java, "-version"), raw, javaLog, deadline);
        if (!Files.readString(javaLog).lines().anyMatch(v -> v.contains("version \"1.8.")))
            throw new VariantScoreAnalysis.Unavailable("Select a Java 8 runtime. " + SETUP);
        var program = List.of(java, "-Xmx" + heap + "m", "-jar", jar.toString());
        var base = new ArrayList<>(program);
        base.addAll(List.of("-e", expression.toString(), "-t", regulators.toString(), "-o", raw.toAbsolutePath().toString(),
                "-p", Double.toString(p), "--threads", Integer.toString(threads)));
        if (o.containsKey("calibration")) {
            Path source = requiredFile(o, "calibration");
            String name = source.getFileName().toString();
            if (!name.matches("miThreshold_p[0-9.Ee+\\-]+_samples" + panel.samples() + "\\.txt"))
                throw new IOException("Supply the original MI calibration filename for the expression sample count");
            Files.copy(source, raw.resolve(name));
            m.put("calibration_source", "user-supplied original threshold");
        } else {
            var cmd = new ArrayList<>(base);
            cmd.addAll(List.of("-s", Integer.toString(seed), "--calculateThreshold"));
            launch(cmd, raw, raw.resolve("threshold.log"), deadline);
            m.put("calibration_source", "original seeded threshold calculation");
        }
        Path calibration;
        try (var files = Files.newDirectoryStream(raw, "miThreshold_*.txt")) {
            var it = files.iterator();
            if (!it.hasNext()) throw new IOException("The original threshold stage did not produce a calibration file");
            calibration = it.next();
            if (it.hasNext()) throw new IOException("The original threshold stage produced multiple calibration files");
        }
        double cutoff = Double.parseDouble(Files.readString(calibration).strip());
        if (!Double.isFinite(cutoff) || cutoff < 0) throw new IOException("Original release produced an invalid MI cutoff");
        m.put("calibrated_mi_threshold_nats", cutoff); m.put("calibration_sha256", FollowupSupport.hash(calibration));
        m.put("calibration_filename", calibration.getFileName().toString());
        for (int i = 0; i < n; i++) {
            var cmd = new ArrayList<>(base);
            cmd.addAll(List.of("-s", Integer.toString(seed + i)));
            if (!multi) cmd.add("--nobootstrap");
            if (o.containsKey("no-dpi")) cmd.add("--nodpi");
            Path log = raw.resolve("seed-" + (seed+i) + ".log");
            launch(cmd, raw, log, deadline);
            if (!Files.readString(log).contains("MI threshold file is present"))
                throw new IOException("Original release could not use the calibration. Recalculate it for this p-value and sample count");
        }
        if (multi) {
            try (var files = Files.list(raw)) {
                if (files.filter(f -> f.getFileName().toString().matches("bootstrapNetwork_.*\\.txt")).count() != n)
                    throw new IOException("The original release did not produce one network per requested bootstrap");
            }
            var cmd = new ArrayList<>(program);
            cmd.addAll(List.of("-o", raw.toAbsolutePath().toString(), "--consolidate"));
            if (o.containsKey("no-bonferroni")) cmd.add("--nobonferroni");
            launch(cmd, raw, raw.resolve("consolidate.log"), deadline);
        }
        Path result = raw.resolve(multi ? "network.txt" : "nobootstrap_network.txt");
        if (!Files.isRegularFile(result)) throw new IOException("Original release did not produce the expected network");
        long edges = verifyNetwork(result, multi, panel);
        m.put("edge_count", edges);
        if (edges == 0) warnings.add("The original release returned zero edges at these settings.");
        if (!exprHash.equals(FollowupSupport.hash(expression)) || !regHash.equals(FollowupSupport.hash(regulators)) || !SHA.equals(FollowupSupport.hash(jar)))
            throw new IOException("Input or runtime changed during analysis");
        Files.copy(result, work.resolve("network.tsv"));
    }

    private static long verifyNetwork(Path file, boolean multi, Panel panel) throws IOException {
        try (var in = Files.newBufferedReader(file)) {
            String h = "Regulator\tTarget\tMI" + (multi ? "\tpvalue" : "");
            if (!h.equals(in.readLine())) throw new IOException("Unexpected header from original ARACNe-AP");
            long count = 0; String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != (multi ? 4 : 3) || !panel.regulators().contains(fields[0]) || !panel.genes().contains(fields[1]))
                    throw new IOException("Unexpected edge identifiers in original network row " + (count+2));
                double mi = Double.parseDouble(fields[2]);
                if (!Double.isFinite(mi) || mi < 0) throw new IOException("Invalid MI in original network row " + (count+2));
                if (multi) {
                    double p = Double.parseDouble(fields[3]);
                    if (!(p >= 0 && p <= 1)) throw new IOException("Invalid edge p-value in original network row " + (count+2));
                }
                count++;
            }
            return count;
        }
    }

    private static void launch(List<String> command, Path work, Path log, long deadline) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not start Java 8. " + SETUP); }
        try {
            process.getOutputStream().close();
            long remaining = deadline - System.nanoTime();
            if (remaining <= 0 || !process.waitFor(remaining, TimeUnit.NANOSECONDS)) throw new IOException("ARACNe-AP exceeded the total --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String msg = Files.readString(log).strip();
            if (msg.length() > 1500) msg = msg.substring(msg.length()-1500);
            throw new IOException("Original process exited " + process.exitValue() + ". " + msg);
        }
    }
}
