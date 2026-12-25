/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P234 calibration from a complete phenotype frame, or from published set counts. */
final class SusieCalibration {
    private SusieCalibration() {}

    static final String HELP = """
        susie-tools calibrate --phenotypes ROSTER --seed INT --rscript EXE --r-libraries PATHS --out NEW
          Fit original and once-per-phenotype row-shuffled designs with original susieR 0.12.35.
          ROSTER columns: type phenotype_id cluster_id design phenotype (relative TSV paths).
          Use R 4.6.1. List libraries in lookup order separated by ; on Windows or : on Unix.
          Optional --timeout-seconds INT (default 86400). Keep all individual inputs private.
        susie-tools calibrate --phenotypes IDS --sets TSV --null-method METHOD --out NEW
          Java summary. IDS columns: type phenotype_id (include zero-set phenotypes).
          TSV starts with arm type phenotype_id cs_id. Arms original and shuffled. Types eqtl and pcqtl.
          METHOD is genotype-rows, shuffled-expression or original-only (no null or Fisher comparison).
        susie-tools calibrate --counts TSV --out NEW
          Java Fisher test of one row: original_eqtl original_pcqtl shuffled_eqtl shuffled_pcqtl.
          Inputs are tab-separated with headers. Count sets, not members or significant phenotypes.
          Read WARNINGS.md. Missing input/runtime skips with exit 3. Correct errors after exit 2.
          See docs/literature/susie-calibration.md for the paper and notebook differences.
        """;
    private static final String PROFILE = "SuSiE-0.12.35-R4.6.1";
    private static final String[] COUNTS = {"original_eqtl","original_pcqtl","shuffled_eqtl","shuffled_pcqtl"};
    private static final Set<String> FIT = Set.of("out","phenotypes","rscript","r-libraries","seed","timeout-seconds");
    private static final Set<String> SUMMARY = Set.of("out","phenotypes","sets","null-method");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help","-h").contains(args[0])) { out.print(HELP); return 0; }
        try {
            String[] flags = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            var allowed = new HashSet<>(FIT);
            allowed.addAll(SUMMARY);
            allowed.add("counts");
            var opts = FollowupSupport.options(flags, allowed);
            return VariantScoreAnalysis.execute("susie-tools","calibrate",opts,out,err,
                    (dir,meta,warnings) -> analyze(opts,dir,meta,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See susie-tools calibrate --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        boolean counts = opts.containsKey("counts"), imported = opts.containsKey("sets");
        Set<String> allowed = counts ? Set.of("counts","out") : imported ? SUMMARY : FIT;
        for (String option : opts.keySet()) if (!allowed.contains(option))
            throw new IOException("Incompatible --" + option + ". Choose one calibration input mode");
        warnings.add("The paper describes genotype-row shuffles. Its S3 notebook shuffles expression and "
                + "recomputes PCs. Keep those procedures and the public archive separate. "
                + "Fisher's test compares credible-set counts, not phenotype fractions or FDR.");
        if (counts) {
            var source = input(opts, "counts");
            meta.put("counts_sha256", source.sha256());
            meta.put("calibration_mode", "counts-only");
            try (var table = open(source.path(), COUNTS)) {
                var it = table.iterator();
                if (!table.getHeaderNames().equals(List.of(COUNTS)) || !it.hasNext())
                    throw new IOException("Provide one row in the documented four-column count table");
                var row = it.next();
                if (!row.isConsistent() || it.hasNext()) throw new IOException("Expected one complete count row");
                int[] cells = new int[4];
                for (int i = 0; i < cells.length; i++) {
                    if (!row.get(i).matches("[0-9]+")) throw new IOException("Use nonnegative set counts");
                    cells[i] = Integer.parseInt(row.get(i));
                }
                SusieCalibrationSummary.writeFisher(dir, cells[0], cells[1], cells[2], cells[3]);
            }
            source.check();
            warnings.add("Aggregate counts cannot recover the number of phenotypes with a signal.");
            return;
        }

        var roster = input(opts, "phenotypes");
        meta.put("phenotypes_sha256", roster.sha256());
        Map<String,List<String>> ids = new LinkedHashMap<>();
        for (String type : List.of("eqtl","pcqtl")) ids.put(type, new ArrayList<>());
        var jobs = readRoster(roster, ids, !imported);
        int n = ids.get("eqtl").size();
        if (n == 0 || n != ids.get("pcqtl").size())
            throw new IOException("Supply equal, nonempty eqtl and pcqtl rosters, including zero-set phenotypes");
        meta.put("phenotypes_per_type", n);
        if (imported) {
            String method = FollowupSupport.required(opts, "null-method");
            if (!Set.of("genotype-rows","shuffled-expression","original-only").contains(method))
                throw new IOException("Declare genotype-rows, shuffled-expression or original-only");
            var sets = input(opts, "sets");
            meta.put("calibration_mode", "imported");
            meta.put("null_method", method);
            meta.put("sets_sha256", sets.sha256());
            SusieCalibrationSummary.write(dir, ids, sets.path(), method.equals("original-only"));
            sets.check();
            warnings.add(method.equals("original-only") ? "No null data supplied. No Fisher test was performed."
                    : "Confirm that both arms completed for every phenotype. Missing memberships count as zero sets.");
        } else {
            fit(opts, dir, jobs, meta, warnings);
            SusieCalibrationSummary.write(dir, ids, dir.resolve("sets.tsv"));
        }
        roster.check();
    }

    private record Job(String type, String id, String cluster, Path design, Path phenotype) {}

    private static List<Job> readRoster(Pin roster, Map<String,List<String>> ids, boolean fit) throws IOException {
        String[] header = fit ? new String[]{"type","phenotype_id","cluster_id","design","phenotype"}
                : new String[]{"type","phenotype_id"};
        var jobs = new ArrayList<Job>();
        var designs = new HashMap<String,Path>();
        var balance = new HashMap<String,Integer>();
        var seen = new HashSet<List<String>>();
        var format = org.apache.commons.csv.CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
                .setIgnoreEmptyLines(false).get();
        try (var table = open(roster.path(), format, header)) {
            if (!table.getHeaderNames().equals(List.of(header)))
                throw new IOException("Require roster columns " + String.join(", ", header));
            for (var row : table) {
                for (String key : header) if (!SusieCalibrationSummary.identifier(field(row,key)))
                    throw new IOException("Invalid " + key + " at row " + row.getRecordNumber());
                String type = row.get(0), id = row.get(1);
                if (!ids.containsKey(type) || !seen.add(List.of(type,id)))
                    throw new IOException("Check repeated phenotype or unknown type for " + id);
                ids.get(type).add(id);
                if (!fit) continue;
                String cluster = row.get(2);
                Path design = roster.path().resolveSibling(row.get(3)).normalize();
                Path phenotype = roster.path().resolveSibling(row.get(4)).normalize();
                if (!designs.computeIfAbsent(cluster, k -> design).equals(design))
                    throw new IOException("Use one shared design per cluster. Check " + cluster);
                balance.merge(cluster, type.equals("eqtl") ? 1 : -1, Integer::sum);
                jobs.add(new Job(type,id,cluster,design,phenotype));
            }
        }
        if (balance.values().stream().anyMatch(k -> k != 0))
            throw new IOException("Require one PC for each gene within every cluster");
        return jobs;
    }

    private static String order(int size, SplittableRandom rng) {
        int[] source = new int[size];
        for (int i = 0; i < size; i++) {
            int j = rng.nextInt(i + 1);
            source[i] = source[j];
            source[j] = i + 1;
        }
        var text = new StringJoiner(",");
        for (int s : source) text.add(Integer.toString(s));
        return text.toString();
    }

    private static void fit(Map<String,String> opts, Path dir, List<Job> jobs, Map<String,Object> meta,
                            List<String> warnings) throws Exception {
        if (!opts.containsKey("rscript") || !opts.containsKey("r-libraries"))
            throw new VariantScoreAnalysis.Unavailable("Provide --rscript and --r-libraries for " + PROFILE);
        int seed = Integer.parseInt(FollowupSupport.required(opts,"seed"));
        if (seed < 0) throw new IOException("Choose a nonnegative integer seed");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,604800);
        String[] libs = opts.get("r-libraries").split(Pattern.quote(File.pathSeparator),-1);
        var libraries = new ArrayList<String>();
        for (String lib : libs) {
            if (lib.isBlank() || lib.contains("\n") || lib.contains("\r"))
                throw new IOException("Supply explicit nonempty library paths in lookup order");
            libraries.add(Path.of(lib).toAbsolutePath().normalize().toString());
        }
        var rng = new SplittableRandom(seed);
        Path worker = Files.createDirectory(dir.resolve("worker"));
        Map<Path,Pin> inputs = new LinkedHashMap<>();
        var sizes = new HashMap<Path,Integer>();
        try (var perm = output(dir, "permutations.tsv", "type","phenotype_id","order");
             var plan = Files.newBufferedWriter(worker.resolve("jobs.tsv"));
             var inputsList = output(dir,"inputs.tsv","type","phenotype_id","cluster_id",
                     "design_sha256","phenotype_sha256","samples")) {
            plan.write("type\tphenotype_id\tdesign\tphenotype\torder\n");
            for (Job job : jobs) {
                for (Path file : List.of(job.design, job.phenotype)) {
                    if (!inputs.containsKey(file)) inputs.put(file, Pin.read(file));
                }
                if (!sizes.containsKey(job.design)) {
                    try (var lines = Files.lines(job.design)) {
                        int samples = Math.toIntExact(lines.count() - 1);
                        if (samples < 3) throw new IOException("Need at least three observations for " + job.id);
                        sizes.put(job.design, samples);
                    }
                }
                int n = sizes.get(job.design);
                String order = order(n, rng);
                plan.write(String.join("\t",job.type,job.id,job.design.toString(),job.phenotype.toString(),order));
                plan.newLine();
                perm.printRecord(job.type,job.id,order);
                inputsList.printRecord(job.type,job.id,job.cluster,inputs.get(job.design).sha256(),
                        inputs.get(job.phenotype).sha256(),n);
            }
        }
        meta.put("calibration_mode", "individual");
        meta.put("profile", PROFILE);
        meta.put("null_method", "genotype-rows");
        meta.put("seed", seed);
        meta.put("permutation", "SplittableRandom inside-out Fisher-Yates in roster order, one-based source rows");
        Files.writeString(worker.resolve("parameters.json"),
                "{\"profile\":\"" + PROFILE + "\",\"seed\":" + seed + ",\"model\":\"INDIVIDUAL\"}\n");
        try {
            SusieWorkflowRuntime.calibrate(dir, Map.of("profile", PROFILE,
                    "rscript", Path.of(opts.get("rscript")).toAbsolutePath().normalize().toString(),
                    "r_libraries", libraries, "timeout_seconds", timeout, "maximum_output_bytes", Long.MAX_VALUE), meta);
        } catch (SusieWorkflowRuntime.Unavailable e) {
            throw new VariantScoreAnalysis.Unavailable(e.getMessage());
        }
        for (var pin : inputs.values()) {
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                throw new IOException("An input changed during fitting. Restore " + pin.path());
        }
        for (String file : List.of("pip.tsv","sets.tsv","fits.tsv","runtime.json"))
            Files.move(worker.resolve(file), dir.resolve(file));
        for (String message : Files.readAllLines(worker.resolve("warnings.txt")))
            if (!message.isBlank()) warnings.add("susieR warning. " + message);
        warnings.add("Review sample order, cluster windows, MAF and covariate adjustment before use. "
                + "Keep row permutations, file paths and fitted outputs private. This command holds phenotypes fixed.");
    }
}
