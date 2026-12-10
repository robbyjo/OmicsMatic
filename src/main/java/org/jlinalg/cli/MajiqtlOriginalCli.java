/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the two authors' Python programs from a user-supplied MAJIQTL checkout. */
final class MajiqtlOriginalCli {
    static final String HELP = """
            majiqtl associate-original --vcf FILE --bed FILE --mode psi|count --out NEW
              [--total-bed FILE] [--window BP] [--window-pos gene|ss|tss] [--chrom CHR]
              [--covariates TSV] [--threads N] [--python PATH] [--source-dir DIR]
            majiqtl sgene-original --vcf FILE --bed PSI_FILE --out NEW
              (--association-dir PREVIOUS_RUN | --association-prefix PREFIX)
              [--window BP] [--threads N] [--seed N] [--gp-model OFFICIAL_FILE]
            Both commands accept --timeout-seconds N and use indexed bgzip VCF and BED tables.
            Count mode uses junction counts in --bed and corresponding totals in --total-bed.
            The default window is 100000 bp about the gene and the default worker count is 1.
            Outputs include associations.tsv or genes.tsv, exact original shards, settings.tsv
            and original.log. The weighted module requires the official GP and CPython 3.9.
            See docs/literature/majiqtl/ORIGINAL.md for releases, licensing and setup.
            """;
    static final String COMMIT = "624e75ac6f8a7796b4891bca5e79ae95709314c0";
    private static final String SETUP = "Supply your permitted MAJIQTL checkout at " + COMMIT
            + " with --source-dir (or MAJIQTL_SOURCE_DIR) and a working --python (or MAJIQTL_PYTHON). "
            + "See tools/literature/majiqtl/runtime_install.py.";
    private MajiqtlOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        return run("associate-original", args, out, err);
    }

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (!Set.of("associate-original","sgene-original").contains(op)) {
            err.println("FAIL2. Unknown original MAJIQTL operation " + op);
            return 2;
        }
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = new HashSet<>(Set.of("vcf","bed","window","threads","source-dir","python","out","timeout-seconds"));
            allowed.addAll(op.equals("associate-original") ? List.of("mode","total-bed","window-pos","chrom","covariates")
                    : List.of("association-dir","association-prefix","gp-model","seed"));
            var opts = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("majiqtl", op, opts, out, err,
                    (work, manifest, warnings) -> execute(op, opts, work, manifest, warnings));
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See majiqtl " + op + " --help.");
            return 2;
        }
    }

    private static String file(Map<String,String> opts, String key, boolean indexed,
                               Map<String,Object> manifest) throws IOException {
        Path p = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new IOException("Missing --" + key + " input " + p);
        manifest.put(key + "_sha256", FollowupSupport.hash(p));
        if (indexed) {
            Path index = Path.of(p + ".tbi");
            if (!Files.isRegularFile(index)) throw new IOException("Missing " + key + " tabix index. Index the BGZF file with tabix -p " + (key.equals("vcf") ? "vcf" : "bed"));
            manifest.put(key + "_index_sha256", FollowupSupport.hash(index));
        }
        return p.toString();
    }
    private static void checkPrevious(Path folder, int window, int threads, Map<String,Object> current) throws IOException {
        Path settings=folder.resolve("settings.tsv");
        if (!Files.isRegularFile(settings))
            throw new IOException("Missing prior settings.tsv; use --association-prefix for raw original PSI shards");
        Map<String,String> prior=new HashMap<>();
        for (String line:Files.readAllLines(settings)) {
            String[] fields=line.split("\t",-1);
            if (fields.length!=2 || prior.putIfAbsent(fields[0],fields[1])!=null)
                throw new IOException("Malformed prior settings.tsv");
        }
        if (!"psi".equals(prior.get("mode")))
            throw new IOException("sGene requires PSI associations. The last original count field is fit status rather than a t-statistic");
        if (!Integer.toString(threads).equals(prior.get("workers")) || !Integer.toString(window).equals(prior.get("window_bp")) || !"gene".equals(prior.get("window_pos")))
            throw new IOException("Use the same worker count and gene-centered window as the preceding PSI run");
        Path manifest=folder.resolve("manifest.yaml");
        if (!Files.isRegularFile(manifest))
            throw new IOException("Missing prior manifest.yaml; use --association-prefix for raw original PSI shards");
        var loader=new org.yaml.snakeyaml.constructor.SafeConstructor(new org.yaml.snakeyaml.LoaderOptions());
        try (var reader=Files.newBufferedReader(manifest)) {
            Object obj=new org.yaml.snakeyaml.Yaml(loader).load(reader);
            if (!(obj instanceof Map<?,?> previous)) throw new IOException("Invalid prior manifest.yaml");
            for (String key:List.of("vcf_sha256","bed_sha256","vcf_index_sha256","bed_index_sha256"))
                if (previous.containsKey(key) && !Objects.equals(previous.get(key),current.get(key)))
                    throw new IOException("Input differs from the previous PSI run ("+key+")");
        }
    }

    private static void execute(String op, Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var cfg = new LinkedHashMap<String,String>();
        boolean associations = op.equals("associate-original");
        cfg.put("op",op);
        cfg.put("vcf",file(opts,"vcf",true,manifest));
        cfg.put("bed",file(opts,"bed",true,manifest));
        int window = FollowupSupport.integer(opts,"window",100000,1,Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(opts,"threads",1,1,1024);
        cfg.put("window",Integer.toString(window));
        cfg.put("threads",Integer.toString(threads));
        if (associations) {
            String mode = FollowupSupport.required(opts,"mode");
            if (!Set.of("psi","count").contains(mode) || mode.equals("count") != opts.containsKey("total-bed"))
                throw new IOException("Use --mode psi with a single BED or --mode count with --total-bed");
            cfg.put("mode",mode);
            if (mode.equals("count")) cfg.put("total",file(opts,"total-bed",true,manifest));
            if (opts.containsKey("covariates")) cfg.put("covariates",file(opts,"covariates",false,manifest));
            String position = opts.getOrDefault("window-pos","gene");
            if (!Set.of("gene","ss","tss").contains(position)) throw new IOException("Use --window-pos gene, ss or tss");
            cfg.put("position",position);
            cfg.put("chrom",opts.getOrDefault("chrom","all"));
        } else {
            if (opts.containsKey("association-dir") == opts.containsKey("association-prefix"))
                throw new IOException("Choose exactly one previous --association-dir or --association-prefix");
            if (opts.containsKey("association-dir")) checkPrevious(Path.of(opts.get("association-dir")),window,threads,manifest);
            Path prefix = opts.containsKey("association-dir") ? Path.of(opts.get("association-dir")).resolve("shards/association")
                    : Path.of(opts.get("association-prefix"));
            cfg.put("prefix",prefix.toAbsolutePath().normalize().toString());
            if (opts.containsKey("seed")) {
                long seed = Long.parseLong(opts.get("seed"));
                if (threads != 1 || seed < 0 || seed > 4294967295L)
                    throw new IOException("For repeatable legacy NumPy draws, use one worker and a seed in 0..4294967295");
                cfg.put("seed",Long.toString(seed));
            }
            if (opts.containsKey("gp-model")) cfg.put("model",file(opts,"gp-model",false,manifest));
        }
        String source = opts.getOrDefault("source-dir",System.getenv("MAJIQTL_SOURCE_DIR"));
        if (source == null || !Files.isDirectory(Path.of(source)))
            throw new VariantScoreAnalysis.Unavailable("Missing personal MAJIQTL software. " + SETUP);
        cfg.put("source",Path.of(source).toAbsolutePath().normalize().toString());
        cfg.put("work",work.toAbsolutePath().toString());
        String python = FollowupSupport.executable(opts.getOrDefault("python",
                System.getenv().getOrDefault("MAJIQTL_PYTHON","python3")));
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",14400,1,604800);
        manifest.put("source_commit",COMMIT);
        manifest.put("window_bp",window);
        manifest.put("workers",threads);
        Path scratch = Files.createTempDirectory(work,".majiqtl-");
        try {
            for (String name : List.of("original.py","source-lock.json")) {
                try (var input = MajiqtlOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/majiqtl/" + name)) {
                    if (input == null) throw new IOException("Missing packaged MAJIQTL bridge. Restore the application JAR");
                    Files.copy(input,scratch.resolve(name));
                }
            }
            var lines = new ArrayList<String>();
            for (var entry : cfg.entrySet()) {
                if (entry.getValue().chars().anyMatch(Character::isISOControl))
                    throw new IOException("Option values and file paths may not contain control characters");
                lines.add(entry.getKey() + "\t" + entry.getValue());
            }
            Files.write(scratch.resolve("args.tsv"),lines);
            Path log = work.getParent().resolve("original.log");
            var pb = new ProcessBuilder(python,scratch.resolve("original.py").toString())
                    .directory(scratch.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            pb.environment().put("PYTHONDONTWRITEBYTECODE","1");
            pb.environment().put("OMP_NUM_THREADS","1");
            pb.environment().put("OPENBLAS_NUM_THREADS","1");
            Process proc;
            try { proc=pb.start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not start Python. " + SETUP); }
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("MAJIQTL timed out. Inspect original.log or raise --timeout-seconds");
            } finally {
                if (proc.isAlive()) {
                    OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                    proc.destroyForcibly();
                }
            }
            if (proc.exitValue()!=0) {
                String detail;
                try (var output = Files.lines(log)) {
                    detail = output.filter(x -> x.startsWith("MAJIQTL ")).reduce((a,b)->b)
                            .orElse("Original Python process exited " + proc.exitValue());
                }
                if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
                throw new IOException(detail + ". Inspect original.log and the indexed input tables");
            }
            for (String name : List.of("settings.tsv",associations ? "associations.tsv" : "genes.tsv"))
                if (!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name))==0)
                    throw new IOException("Missing MAJIQTL output " + name);
            if (Files.exists(work.resolve("source-warnings.txt")))
                warnings.addAll(Files.readAllLines(work.resolve("source-warnings.txt")));
        } finally { FollowupSupport.removeTree(scratch); }
    }
}
