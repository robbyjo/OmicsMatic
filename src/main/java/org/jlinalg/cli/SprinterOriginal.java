/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;

/** Runs the verified console entry point of the user's SPRINTER v1.0.0 environment. */
final class SprinterOriginal {
    private SprinterOriginal() {}

    private static final List<String> MAIN = List.of("reference", "minreads", "rtreads", "cnreads", "minnumcells",
            "minpropcells", "propsphase", "strictgc", "maxploidy", "quantile", "alpha", "repliseq",
            "visual", "visualcn", "jobs", "seed");
    private static final List<String> DEV = List.of("rtscores", "gapsfile", "gccont", "fixclones", "pvalcorr",
            "fixploidyref", "segtest", "summarystat", "meanmethod", "gccorr", "rtdata", "subsample", "minrtreads",
            "minfracbins", "combinert", "combinecn", "maxgap", "nortbinning", "nogcaggregate", "nocorrgcintercept",
            "clonethreshold", "rescuethreshold", "fastsphase", "fastcns", "devmode");
    private static final Set<String> FLAGS = Set.of("strictgc", "visual", "visualcn", "nortbinning", "nogcaggregate",
            "nocorrgcintercept", "fastsphase", "fastcns", "devmode");
    private static final Set<String> FILES = Set.of("reference", "rtscores", "gapsfile", "gccont", "fixclones", "rtdata");
    private static final List<String> INPUT = List.of("CHR", "START", "END", "CELL", "NORM_COUNT", "COUNT", "RAW_RDR");
    private static final String RUNTIME = "Provide the Python interpreter from your eligible SPRINTER v1.0.0 "
            + "environment with --python or SPRINTER_PYTHON. See sprinter run-original --help";
    private static final String HELP = """
            sprinter run-original --input COUNTS.tsv[.gz] --out NEW --python ENV/bin/python
                [--executable ENV/bin/sprinter] [--reference INDEXED_HG19_FASTA] [--jobs N]
                [--seed N] [--minreads N] [--rtreads N] [--cnreads N] [--minnumcells N]
                [--fixclones CELL_CLONE.tsv] [--timeout-seconds N]
            Use the authors' licensed SPRINTER v1.0.0 Bioconda environment for eligible academic
            research. Supply --python or --executable (or set SPRINTER_PYTHON). The count table
            contains CHR, START, END, CELL, NORM_COUNT, COUNT and RAW_RDR at hg19 50-kb bins.
            Headerless input uses that column order. The default uses packaged hg19 GC content.
            --jobs defaults to 1. All other scientific defaults come from the pinned release.
            Scientific options use original long names and values. Use true or false to request
            an upstream flag. For fastsphase and fastcns, true passes the original store_false
            flag and disables the fast algorithm. Development options are placed after "dev".
            Main options: %s
            Development options: %s
            Original phase/clone, cell and consensus copy-number tables and conditional
            replication-timing products appear under NEW. See WARNINGS.md when present.
            """.formatted(String.join(", ", MAIN), String.join(", ", DEV));

    static int run(String[] args, PrintStream out, PrintStream err) {
        int offset = args.length > 0 && args[0].equals("run-original") ? 1 : 0;
        String[] options = Arrays.copyOfRange(args, offset, args.length);
        if (options.length == 0 || Arrays.stream(options).anyMatch(arg -> arg.equals("--help") || arg.equals("-h"))
                || options[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = new HashSet<>(MAIN);
            allowed.addAll(DEV);
            allowed.addAll(List.of("input", "out", "python", "executable", "timeout-seconds"));
            var opt = FollowupSupport.options(options, allowed);
            return VariantScoreAnalysis.execute("SPRINTER", "run-original", opt, out, err,
                    (work, record, warnings) -> execute(opt, work, record, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sprinter run-original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opt, Path work, Map<String,Object> record,
                                List<String> warnings) throws Exception {
        int timeout = FollowupSupport.integer(opt, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        int jobs = FollowupSupport.integer(opt, "jobs", 1, 1, Integer.MAX_VALUE);
        Path input = requiredFile(FollowupSupport.required(opt, "input"), "input");
        checkInput(input);
        var fileHashes = new LinkedHashMap<String,String>();
        var args = new ArrayList<String>();
        args.add(input.toString());
        addOptions(opt, MAIN, args, fileHashes);
        if (!opt.containsKey("jobs")) args.addAll(List.of("--jobs", Integer.toString(jobs)));
        var development = new ArrayList<String>();
        addOptions(opt, DEV, development, fileHashes);
        if (!development.isEmpty()) {
            args.add("dev");
            args.addAll(development);
        }
        record.put("upstream_arguments", args);
        record.put("scientific_input_sha256", fileHashes);
        record.put("upstream_tag", "v1.0.0");
        record.put("upstream_commit", "f75e87db86726176ca5ad00d5ed6d55ea3cbeddf");
        Path python = interpreter(opt);
        Path root = work.getParent();
        Path scratch = Files.createTempDirectory(root, ".sprinter-launch-");
        try {
            Path launch = scratch.resolve("launch.py");
            try (var resource = SprinterOriginal.class.getResourceAsStream("sprinter-original/launch.py")) {
                if (resource == null) throw new IOException("Rebuild the OmicsMatic JAR with the SPRINTER launcher resource");
                Files.copy(resource, launch);
            }
            Path missing = scratch.resolve("missing.txt");
            var cmd = new ArrayList<>(List.of(python.toString(), "-I", "-B", launch.toString(),
                    root.resolve("runtime.json").toString(), missing.toString()));
            cmd.addAll(args);
            var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(root.resolve("original.log").toFile());
            var env = builder.environment();
            env.put("MPLBACKEND", "Agg");
            env.put("MPLCONFIGDIR", scratch.toString());
            env.put("NUMBA_CACHE_DIR", scratch.toString());
            env.put("TMPDIR", scratch.toString());
            env.put("PATH", python.getParent() + java.io.File.pathSeparator + env.getOrDefault("PATH", ""));
            for (String key : List.of("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"))
                env.put(key, "1");
            Process child;
            try {
                child = builder.start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". " + ex.getMessage());
            }
            int exit;
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("SPRINTER exceeded --timeout-seconds. Inspect original.log and allow more time");
                exit = child.exitValue();
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly();
                    child.waitFor(10, TimeUnit.SECONDS);
                }
            }
            record.put("original_exit_code", exit);
            if (exit == 3 && Files.isRegularFile(missing))
                throw new VariantScoreAnalysis.Unavailable(Files.readString(missing).strip() + ". " + RUNTIME);
            if (exit != 0) throw new IOException("SPRINTER exited " + exit
                    + ". Inspect original.log for the original exception and check input, memory and options");
            if (!Files.isRegularFile(root.resolve("runtime.json")))
                throw new IOException("The supplied interpreter did not verify the original SPRINTER entry point");
            verifyProducts(work, record, warnings);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static Path interpreter(Map<String,String> opt) throws IOException {
        String value = opt.get("python");
        if (opt.containsKey("executable")) {
            if (value != null) throw new IllegalArgumentException("Choose one of --python and --executable");
            Path exe = requiredFile(opt.get("executable"), "executable");
            if (!Set.of("sprinter", "sprinter.exe").contains(exe.getFileName().toString()))
                throw new IllegalArgumentException("--executable requires the environment's sprinter console script");
            Path candidate = exe.resolveSibling("python");
            if (exe.getFileName().toString().endsWith(".exe")) candidate = exe.getParent().resolve("../python.exe").normalize();
            value = candidate.toString();
        }
        if (value == null) value = System.getenv("SPRINTER_PYTHON");
        if (value == null || value.isBlank()) throw new VariantScoreAnalysis.Unavailable(RUNTIME);
        Path python = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(python) || !Files.isExecutable(python))
            throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". Interpreter unavailable at " + python);
        return python;
    }

    private static void addOptions(Map<String,String> opt, List<String> keys, List<String> args,
                                   Map<String,String> fileHashes) throws IOException {
        for (String key : keys) {
            if (!opt.containsKey(key)) continue;
            String value = opt.get(key);
            String flag = "--" + (key.equals("reference") ? "refgenome" : key);
            if (FLAGS.contains(key)) {
                if (FollowupSupport.bool(opt, key, false)) args.add(flag);
                continue;
            }
            if (FILES.contains(key)) {
                Path file = requiredFile(value, key);
                value = file.toString();
                fileHashes.put(key, FollowupSupport.hash(file));
                if (key.equals("reference")) {
                    Path index = requiredFile(value + ".fai", "reference FASTA index");
                    fileHashes.put("reference_fai", FollowupSupport.hash(index));
                }
            }
            args.add(flag);
            args.add(value);
        }
    }

    private static Path requiredFile(String text, String label) throws IOException {
        Path path = Path.of(text).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Supply a readable " + label + " at " + path);
        if (Files.size(path) == 0) throw new IOException("The " + label + " file is empty: " + path);
        return path;
    }

    private static void checkInput(Path input) throws IOException {
        try (var reader = FollowupSupport.textReader(input)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("The count table is empty");
            List<String> fields = Arrays.asList(first.split("\t", -1));
            if (fields.containsAll(INPUT)) {
                if (reader.readLine() == null) throw new IOException("The count table contains a header only");
            } else {
                if (fields.size() != INPUT.size() || fields.get(3).isBlank())
                    throw new IOException("Supply the seven named count columns or exactly seven headerless fields");
                try {
                    long start = Long.parseLong(fields.get(1));
                    if (start < 0 || Long.parseLong(fields.get(2)) <= start
                            || Long.parseLong(fields.get(4)) < 0 || Long.parseLong(fields.get(5)) < 0)
                        throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid first headerless count row. Check column order, coordinates and counts");
                }
            }
        }
    }

    private static void verifyProducts(Path work, Map<String,Object> record, List<String> warnings) throws IOException {
        var phases = new TreeMap<String,Long>();
        var cells = new HashSet<String>();
        var clones = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(product(work, "sprinter.output.tsv.gz"))) {
            var header = header(reader.readLine(), "CELL", "PREDICTED_CLONE", "PREDICTED_PHASE", "PVAL_COMB");
            int cell = header.indexOf("CELL"), phase = header.indexOf("PREDICTED_PHASE"),
                    clone = header.indexOf("PREDICTED_CLONE");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] row = line.split("\t", -1);
                if (row.length != header.size() || row[cell].isBlank() || !cells.add(row[cell]))
                    throw new IOException("Malformed or duplicate SPRINTER cell annotation");
                phases.merge(row[phase].isBlank() ? "missing" : row[phase], 1L, Long::sum);
                if (!row[clone].isBlank()) clones.add(row[clone]);
            }
        }
        if (cells.isEmpty()) throw new IOException("SPRINTER emitted no cell annotations");
        record.put("annotated_cells", cells.size());
        record.put("phase_counts", phases);
        record.put("assigned_clone_labels", clones.size());
        record.put("cell_copy_number_rows", rows(work, "cn_all_corrected.tsv.gz", "CELL", "CHR", "START", "END", "CN_TOT"));
        record.put("consensus_copy_number_rows", rows(work, "cn_clones.tsv.gz", "CLONE", "CHR", "START", "END", "CN_CLONE"));
        boolean sample = Files.isRegularFile(work.resolve("rtinferred_sample.tsv.gz"));
        boolean clone = Files.isRegularFile(work.resolve("rtinferred_clones.tsv.gz"));
        if (sample != clone) throw new IOException("Only one of the two original replication-timing tables exists");
        if (clone) {
            record.put("clone_replication_timing_rows", rows(work, "rtinferred_clones.tsv.gz", "CHR", "START", "END", "CLONE", "RT_INFERRED"));
        } else {
            warnings.add("SPRINTER emitted no replication-timing estimates. Check original.log for the number of aneuploid clones with S-phase cells before interpreting this result.");
        }
    }

    private static Path product(Path work, String name) throws IOException {
        Path file = work.resolve(name);
        if (!Files.isRegularFile(file)) throw new IOException("SPRINTER exited without " + name + ". Inspect original.log");
        return file;
    }

    private static List<String> header(String text, String... required) throws IOException {
        if (text == null) throw new IOException("Empty SPRINTER output table");
        var columns = Arrays.asList(text.split("\t", -1));
        if (!columns.containsAll(List.of(required))) throw new IOException("Missing SPRINTER columns " + List.of(required));
        return columns;
    }

    private static long rows(Path work, String file, String... required) throws IOException {
        try (var reader = FollowupSupport.textReader(product(work, file))) {
            var columns = header(reader.readLine(), required);
            long rows = 0;
            String row;
            while ((row = reader.readLine()) != null) {
                int fields = 1;
                for (int i = row.indexOf('\t'); i >= 0; i = row.indexOf('\t', i + 1)) fields++;
                if (fields != columns.size())
                    throw new IOException("Malformed " + file + " at data row " + (rows + 1));
                rows++;
            }
            if (rows == 0) throw new IOException("SPRINTER emitted an empty " + file);
            return rows;
        }
    }
}
