/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Executes READ2.py from its unmodified tagged source in an isolated working directory. */
final class Readv2Original {
    private Readv2Original() {}

    static final String HELP = """
        readv2 original --bfile PREFIX --out NEW [--norm-method median|mean|max|value]
          [--norm-value X] [--window-size 5000000] [--window-est [true|false]]
          [--2pow [true|false]] [--python EXECUTABLE] [--timeout-seconds N]
        Run the authors' READv2 on a PLINK BED/BIM/FAM panel. Outputs include Read_Results.tsv,
        meansP0_AncientDNA_normalized_READv2 and READ.pdf for at most 1,000 input pairs.
        --window-est selects window means. The default uses genome-wide P0 and a block jackknife.
        --2pow selects the alternative relationship cutoffs. --norm-value overrides the method
        when nonzero. The first-degree subtype window is fixed upstream at 20 Mb.
        Set --python or OMICSMATIC_READV2_PYTHON to the Python interpreter in your environment.
        readv2 original --version prints the pinned release and the script's own version.
        """;
    static final String SOURCE_SHA = "63e8915a9887b756173547d0655611a796450cc5cef28c17f79daff4ad1e3134";
    private static final String RELEASE = "READv2 2.1.1 (READ2.py v2.01)";
    private static final String INSTALL = "Create a private Unix-like Python environment with python3 -m venv readv2-env, "
            + "then run readv2-env/bin/python -m pip install numpy==1.26.4 pandas==2.2.3 matplotlib==3.9.4 plinkio==0.9.8 "
            + "and supply --python /absolute/path/to/readv2-env/bin/python";
    private static final String PROBE = """
        import sys
        assert sys.version_info >= (3, 7), 'READv2 requires Python 3.7 or later'
        import numpy, pandas, matplotlib.pyplot
        from plinkio import plinkfile
        try:
            from importlib.metadata import version
        except ImportError:
            from pkg_resources import get_distribution
            def version(name): return get_distribution(name).version
        print(sys.version.split()[0], *[name + '=' + version(name) for name in ('numpy','pandas','matplotlib','plinkio')])
        """;
    private static final String MEANS = "meansP0_AncientDNA_normalized_READv2";
    private static final Set<String> OPTIONS = Set.of("bfile", "out", "norm-method", "norm-value",
            "window-size", "window-est", "2pow", "python", "timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && List.of("--help", "-h", "--version", "-v").contains(args[0])) {
            out.println(args[0].equals("-v") || args[0].equals("--version") ? RELEASE : HELP);
            return 0;
        }
        try {
            var options = Readv2Cli.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("READv2", "original", options, out, err,
                    (dir, manifest, warnings) -> execute(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See readv2 original --help.");
            return 2;
        }
    }

    private static List<String> settings(Map<String,String> o) {
        var args = new ArrayList<>(List.of("private/READ2.py", "--input", "private/panel"));
        String method = o.getOrDefault("norm-method", "median");
        if (!Set.of("mean","median","max","value").contains(method))
            throw new IllegalArgumentException("--norm-method must be median, mean, max or value");
        double value = FollowupSupport.number(o, "norm-value", 0);
        if (value < 0 || (method.equals("value") && value == 0))
            throw new IllegalArgumentException("Supply a positive --norm-value for external normalization");
        args.addAll(List.of("--norm_method", method, "--window_size",
                Integer.toString(FollowupSupport.integer(o, "window-size", 5000000, 1, Integer.MAX_VALUE))));
        if (o.containsKey("norm-value")) args.addAll(List.of("--norm_value", o.get("norm-value")));
        if (FollowupSupport.bool(o, "window-est", false)) args.add("--window_est");
        if (FollowupSupport.bool(o, "2pow", false)) args.add("--2pow");
        return args;
    }

    private static int invoke(String python, List<String> args, Path dir, Path log, int timeout) throws Exception {
        var command = new ArrayList<>(List.of(python, "-B"));
        command.addAll(args);
        var builder = new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("MPLBACKEND", "Agg");
        builder.environment().put("MPLCONFIGDIR", dir.resolve("private/matplotlib").toAbsolutePath().toString());
        Process process;
        try { process = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot start Python " + python + ". " + INSTALL); }
        try {
            if (timeout > 0 && !process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("READv2 reached its time limit. Inspect " + log.getFileName() + " and increase --timeout-seconds");
            return process.waitFor();
        } finally {
            if (process.isAlive()) process.destroyForcibly().waitFor();
        }
    }

    private static long rows(Path table) throws IOException {
        if (!Files.isRegularFile(table)) throw new IOException("READv2 omitted " + table.getFileName() + ". See caller.log");
        try (var lines = Files.lines(table)) {
            long count = lines.count();
            if (count == 0) throw new IOException("READv2 omitted the header in " + table.getFileName());
            return count - 1;
        }
    }

    private static void execute(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var args = settings(o);
        int timeout = o.containsKey("timeout-seconds") ? FollowupSupport.integer(o, "timeout-seconds", 1, 1, Integer.MAX_VALUE) : 0;
        String python = o.getOrDefault("python", System.getenv().getOrDefault("OMICSMATIC_READV2_PYTHON", "python3"));
        if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().normalize().toString();
        var prefix = Path.of(FollowupSupport.required(o, "bfile")).toAbsolutePath().normalize();
        var inputs = new LinkedHashMap<String,Path>();
        for (String ext : List.of("bed","bim","fam")) {
            Path path = Path.of(prefix + "." + ext);
            if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing PLINK input " + path);
            inputs.put(ext, path);
        }
        var temp = Files.createDirectory(dir.resolve("private"));
        try {
            var script = temp.resolve("READ2.py");
            try (var in = Readv2Original.class.getResourceAsStream("/org/jlinalg/omics/readv2/READ2.py")) {
                if (in == null) throw new VariantScoreAnalysis.Unavailable("Reinstall OmicsMatic with its READ2.py resource");
                Files.copy(in, script);
            }
            if (!FollowupSupport.hash(script).equals(SOURCE_SHA)) throw new IOException("Bundled READ2.py checksum mismatch. Reinstall OmicsMatic");
            var probe = dir.getParent().resolve("runtime.log");
            if (invoke(python, List.of("-c", PROBE), dir, probe, 60) != 0)
                throw new VariantScoreAnalysis.Unavailable("READv2 dependency check failed. See runtime.log. " + INSTALL);
            manifest.put("release", RELEASE);
            manifest.put("source_sha256", SOURCE_SHA);
            manifest.put("python", python);
            manifest.put("runtime", Files.readString(probe).strip());
            manifest.put("arguments", args);
            for (var input : inputs.entrySet()) {
                var staged = temp.resolve("panel." + input.getKey());
                Files.copy(input.getValue(), staged);
                manifest.put(input.getKey() + "_sha256", FollowupSupport.hash(staged));
            }
            var log = dir.getParent().resolve("caller.log");
            if (invoke(python, args, dir, log, timeout) != 0)
                throw new IOException("Original READ2.py failed. Inspect caller.log for the upstream message");
            var notices = new LinkedHashMap<String,Long>();
            boolean finished = false;
            try (var lines = Files.newBufferedReader(log)) {
                String line;
                while ((line = lines.readLine()) != null) {
                    if (line.startsWith("READ analysis finished.")) finished = true;
                    String message = null;
                    if (line.contains("no overlapping SNPs for the pair")) message = "Pairs without overlapping SNPs were omitted";
                    else if (line.contains("Heterozygous positions detected")) message = "Pairs with heterozygous calls used half-mismatch contributions";
                    else if (line.contains("seems completely identical")) message = "READv2 flagged apparently identical pairs";
                    else if (line.contains("Warning: Normalization using the median")) message = "Median normalization is sensitive to small sample size";
                    else if (line.contains("RuntimeWarning:")) message = "Python emitted numerical runtime warnings";
                    if (message != null) notices.merge(message, 1L, Long::sum);
                }
            }
            if (!finished) throw new IOException("READv2 did not print its completion message. See caller.log");
            long count = rows(dir.resolve("Read_Results.tsv"));
            if (count != rows(dir.resolve(MEANS))) throw new IOException("Original READv2 output tables have different pair counts. See caller.log");
            manifest.put("reported_pairs", count);
            manifest.put("pdf_generated", Files.isRegularFile(dir.resolve("READ.pdf")));
            if (count == 0) warnings.add("READv2 returned no pairwise estimates. Inspect the input overlap and caller.log.");
            notices.forEach((message, n) -> warnings.add(message + " (" + n + " occurrences). See caller.log for details."));
            for (var input : inputs.entrySet())
                if (!FollowupSupport.hash(input.getValue()).equals(manifest.get(input.getKey() + "_sha256")))
                    throw new IOException("PLINK input changed during READv2: " + input.getValue());
        } finally {
            FollowupSupport.removeTree(temp);
        }
    }
}
