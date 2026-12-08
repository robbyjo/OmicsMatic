/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Executes the external IsoQuant 3.5.0 release on genomic long-read alignments or reads. */
final class IsoquantOriginal {
    static final String HELP = """
        isoquant original --reference FASTA (--bam SORTED.bam | --fastq READS.fa|READS.fq[.gz])
          --data-type nanopore|pacbio_ccs|assembly --out NEW [--annotation GTF|GFF|GFFUTILS.db]
          [--prefix sample --threads 1 --isoquant EXECUTABLE --timeout-seconds 86400]
          [--splice-correction none|default_pacbio|default_ont|conservative_ont|all|assembly]
          [--model-construction reliable|default_pacbio|sensitive_pacbio|fl_pacbio|default_ont|sensitive_ont|all|assembly]
          [--stranded none|forward|reverse --matching exact|precise|default|loose]
          [--report-canonical auto|all|only_stranded|only_canonical --report-novel-unspliced true|false]
          [--polya-requirement auto|never|always]
          [--transcript-quantification STRATEGY --gene-quantification STRATEGY --normalization simple|usable_reads]
          [--no-model-construction true|false --count-exons true|false --check-canonical true|false --sqanti-output true|false --full-length true|false]
        Counting strategies: unique_only, with_ambiguous, unique_splicing_consistent, unique_inconsistent, all.
        The reference genome is required in every mode. Omit --annotation for annotation-free transcript discovery.
        Original assignment, count, TPM and model files are under original/PREFIX/. products.tsv lists their paths.
        Inspect caller.log for detailed upstream warnings. FASTQ/FASTA mapping requires minimap2 on the caller's PATH.
        """;
    private static final Map<String, Set<String>> CHOICES = Map.ofEntries(
        Map.entry("data-type", Set.of("nanopore","pacbio_ccs","assembly")),
        Map.entry("splice-correction", Set.of("none","default_pacbio","default_ont","conservative_ont","all","assembly")),
        Map.entry("model-construction", Set.of("reliable","default_pacbio","sensitive_pacbio","fl_pacbio","default_ont","sensitive_ont","all","assembly")),
        Map.entry("stranded", Set.of("none","forward","reverse")), Map.entry("matching", Set.of("exact","precise","default","loose")),
        Map.entry("report-canonical", Set.of("auto","only_stranded","only_canonical","all")), Map.entry("polya-requirement", Set.of("auto","never","always")),
        Map.entry("normalization", Set.of("simple","usable_reads")));
    private static final Set<String> COUNTING = Set.of("unique_only","with_ambiguous","unique_splicing_consistent","unique_inconsistent","all");
    private static final List<String> SWITCHES = List.of("no-model-construction","count-exons","check-canonical","sqanti-output","full-length");
    private static final Map<String,String> MAPPED = Map.of("splice-correction","splice_correction_strategy",
        "model-construction","model_construction_strategy","matching","matching_strategy","normalization","normalization_method","full-length","fl_data");
    private static final Set<String> OPTIONS;
    static {
        Set<String> keys = new HashSet<>(CHOICES.keySet());
        keys.addAll(SWITCHES);
        keys.addAll(List.of("out","isoquant","reference","annotation","bam","fastq","prefix","threads","timeout-seconds",
            "report-novel-unspliced","transcript-quantification","gene-quantification"));
        OPTIONS = Set.copyOf(keys);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("IsoQuant","original",options,out,err,
                (work,manifest,warnings) -> analyze(options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See isoquant original --help.");
            return 2;
        }
    }

    private static void validate(Map<String,String> options) throws IOException {
        if (options.containsKey("bam") == options.containsKey("fastq")) throw new IOException("Supply exactly one of --bam and --fastq");
        for (String key : List.of("reference","data-type")) if (!options.containsKey(key)) throw new IOException("Supply --"+key);
        String prefix = options.getOrDefault("prefix","sample");
        if (!prefix.matches("[A-Za-z0-9][A-Za-z0-9_.-]*")) throw new IOException("--prefix must be an alphanumeric sample name with optional dots, underscores or dashes");
        for (var choice : CHOICES.entrySet()) if (options.containsKey(choice.getKey()) && !choice.getValue().contains(options.get(choice.getKey())))
            throw new IOException("Unsupported --" + choice.getKey() + "; choose from " + new TreeSet<>(choice.getValue()));
        for (String key : List.of("transcript-quantification","gene-quantification")) if (options.containsKey(key) && !COUNTING.contains(options.get(key)))
            throw new IOException("Unsupported --" + key + "; choose from " + new TreeSet<>(COUNTING));
        for (String key : OPTIONS) if ((SWITCHES.contains(key) || key.equals("report-novel-unspliced")) &&
            options.containsKey(key) && !Set.of("true","false").contains(options.get(key))) throw new IOException("--" + key + " requires true or false");
        if (!options.containsKey("annotation") && "true".equals(options.get("no-model-construction")))
            throw new IOException("Annotation-free analysis needs transcript discovery; supply --annotation for assignment-only quantification");
    }

    private static Path input(Map<String,String> options, String key, Map<String,Object> manifest) throws IOException {
        Path path = Path.of(options.get(key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Restore the requested --" + key + " file");
        if (Files.size(path) == 0) throw new IOException("Empty --" + key + " file");
        manifest.put(key + "_sha256", FollowupSupport.hash(path));
        return path;
    }

    private static int call(List<String> command, Path home, Path log, int seconds) throws Exception {
        var builder = new ProcessBuilder(command).directory(home.getParent().toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("HOME",home.toString());
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Install IsoQuant v3.5.0 with its Python dependencies and provide its executable using --isoquant"); }
        try {
            if (!process.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("IsoQuant exceeded --timeout-seconds. Inspect "+log.getFileName()+" and set a longer limit");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                var children = OwnedProcesses.descendants(process).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
                for (var child:children) if (child.isAlive()) child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }

    private static void analyze(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        validate(options);
        int threads = FollowupSupport.integer(options,"threads",1,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(options,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String prefix = options.getOrDefault("prefix","sample");
        Path installed = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","isoquant","3.5.0","bin","isoquant");
        String exe = options.getOrDefault("isoquant",Files.isExecutable(installed) ? installed.toString() : "isoquant");
        if (options.containsKey("isoquant")) {
            Path actual = Path.of(exe).toAbsolutePath().normalize();
            if (!Files.isRegularFile(actual) || !Files.isExecutable(actual))
                throw new VariantScoreAnalysis.Unavailable("Restore the executable IsoQuant 3.5.0 launcher and provide --isoquant FILE");
            exe = actual.toString();
        }
        Path original = work.resolve("original");
        List<String> cmd = new ArrayList<>(List.of(exe,"--output",original.toString(),"--prefix",prefix,"--threads",Integer.toString(threads)));
        for (String key : List.of("reference","annotation","bam","fastq")) if (options.containsKey(key)) {
            Path p = input(options,key,manifest);
            cmd.add(key.equals("annotation") ? "--genedb" : "--"+key);
            cmd.add(p.toString());
        }
        appendSettings(cmd,options);
        Path home = Files.createDirectory(work.resolve("home"));
        Path log = work.getParent().resolve("caller.log"), version = work.getParent().resolve("version.log");
        if (call(List.of(exe,"--version"),home,version,Math.min(timeout,60)) != 0 ||
                !Files.readAllLines(version).stream().anyMatch(x -> x.strip().equals("IsoQuant 3.5.0")))
            throw new VariantScoreAnalysis.Unavailable("Restore IsoQuant v3.5.0 and its Python dependencies. Inspect version.log");
        manifest.put("release","3.5.0"); manifest.put("threads",threads); manifest.put("caller_options",cmd.subList(3,cmd.size()));
        int status = call(cmd,home,log,timeout);
        FollowupSupport.removeTree(home);
        checkLog(log,status,warnings);
        collectProducts(options,work,original.resolve(prefix),prefix,warnings);
    }

    static void appendSettings(List<String> cmd, Map<String,String> options) {
        for (String key : new TreeSet<>(options.keySet())) {
            String value = options.get(key);
            String flag = "--" + MAPPED.getOrDefault(key,key.replace('-','_'));
            if (SWITCHES.contains(key)) { if (value.equals("true")) cmd.add(flag); }
            else if (CHOICES.containsKey(key) || key.endsWith("-quantification") || key.equals("report-novel-unspliced"))
                cmd.addAll(List.of(flag,value));
        }
    }

    static void checkLog(Path log, int status, List<String> warnings) throws IOException {
        long warningCount = 0;
        boolean complete = false, corruptGtf = false, missingIndex = false, missingTool = false, noAssignments = false, lowPolyA = false;
        try (var lines = Files.newBufferedReader(log)) {
            String line;
            while ((line = lines.readLine()) != null) {
                if (line.contains(" - WARNING - ")) warningCount++;
                if (line.contains("IsoQuant pipeline finished")) complete = true;
                if (line.contains("Input GTF seems to be corrupted")) corruptGtf = true;
                if (line.contains("is not indexed, run samtools")) missingIndex = true;
                if (line.contains("ModuleNotFoundError:") || line.contains("minimap2 is not found!") || line.contains("path to minimap2")) missingTool = true;
                if (line.contains("No reads were assigned to isoforms")) noAssignments = true;
                if (line.contains("PolyA percentage is suspiciously low")) lowPolyA = true;
            }
        }
        if (warningCount > 0) warnings.add("WARNING. IsoQuant reported " + warningCount + " upstream warnings. Inspect caller.log for the affected inputs and records.");
        if (noAssignments) warnings.add("WARNING. IsoQuant assigned no reads to reference isoforms. Check that reads and annotation share genomic coordinates.");
        if (lowPolyA) warnings.add("WARNING. IsoQuant reported a low poly(A) fraction. It expects reads with poly(A) tails retained; inspect caller.log and the model's --polya-requirement setting.");
        if (corruptGtf) throw new IOException("IsoQuant rejected the annotation. Inspect caller.log for duplicate or malformed features and supply a validated GTF");
        if (missingIndex) throw new VariantScoreAnalysis.Unavailable("Sort and index the genomic BAM with samtools, retain its adjacent index, and retry");
        if (missingTool) throw new VariantScoreAnalysis.Unavailable("Restore the Python dependencies and minimap2 for raw-read mapping. Inspect caller.log");
        if (status != 0 || !complete) throw new IOException("IsoQuant exited "+status+" without successfully completing analysis. Inspect caller.log");
    }

    private static void collectProducts(Map<String,String> options, Path work, Path sample, String prefix, List<String> warnings) throws IOException {
        boolean annotated = options.containsKey("annotation"), models = !"true".equals(options.get("no-model-construction"));
        List<String> required = new ArrayList<>();
        if (annotated) required.addAll(List.of("read_assignments.tsv.gz","gene_counts.tsv","gene_tpm.tsv","transcript_counts.tsv","transcript_tpm.tsv"));
        if (models) required.addAll(List.of("transcript_models.gtf","transcript_model_counts.tsv","transcript_model_tpm.tsv","transcript_model_reads.tsv.gz"));
        for (String suffix : required) if (!Files.isRegularFile(sample.resolve(prefix + "." + suffix)))
            throw new IOException("IsoQuant did not generate the expected " + suffix + ". Inspect caller.log");
        if (models) {
            try (var rows = Files.lines(sample.resolve(prefix + ".transcript_model_counts.tsv"))) {
                if (rows.noneMatch(line -> !line.isBlank() && !line.startsWith("#") && !line.startsWith("__")))
                    warnings.add("WARNING. IsoQuant produced zero transcript models. Inspect read coverage and the original model-construction settings.");
            }
        }
        try (var table = VariantScoreAnalysis.output(work,"products.tsv","file","bytes"); var files = Files.list(sample)) {
            for (Path file : files.filter(Files::isRegularFile).sorted().toList())
                table.printRecord(work.relativize(file).toString().replace(File.separatorChar,'/'),Files.size(file));
        }
    }

    private IsoquantOriginal() {}
}
