/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs a pinned, user-supplied Oxford SNPTEST binary without changing genotype probabilities. */
final class SnptestOriginal {
    private SnptestOriginal() {}
    private static final String SHA = "fe687e940d66022b8846fcc102a2d34cc4307e83caa6d4783fb75e643b2cd859";
    private static final Set<String> OPS = Set.of("newml-original", "expected-original", "score-original", "ml-original");
    private static final Set<String> FORMATS = Set.of("gen", "bgen", "vcf");
    private static final String SETUP = "Supply your own authorized Oxford SNPTEST 2.5.6 Linux x86-64 executable with --snptest or SNPTEST_BIN. See docs/literature/snptest/ORIGINAL.md";
    private static final String HELP = """
            snptest newml-original|expected-original|score-original|ml-original --gen FILE --sample FILE --pheno NAME --out NEW
              --bgen FILE or --vcf FILE instead of --gen; --gp-field GP selects the VCF genotype probability field
              --covariates NAME[,NAME...] --exclude-samples FILE (repeatable) --chromosome 1..22
              --minimum-predictor-count N --hwe --timeout-seconds N --snptest PATH
              newml-original: --min-samples N (original lower_sample_limit), --interaction NAME fits the upstream genotype by named covariate model
            Fits the original additive frequentist test with the selected algorithm. Output includes the complete
            original association table (associations.out), screen log and original log. Supply authorized software.
            """;

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (!OPS.contains(op)) { err.println("FAIL2. Unknown original SNPTEST operation " + op); return 2; }
        if (args.length == 0 || (args.length == 1 && Set.of("help","--help","-h").contains(args[0]))) { out.print(HELP); return 0; }
        try {
            Set<String> allowed = new HashSet<>(Set.of("snptest","sample","pheno","out","covariates","chromosome",
                    "minimum-predictor-count","hwe","timeout-seconds","gp-field"));
            allowed.addAll(FORMATS);
            if (op.equals("newml-original")) allowed.addAll(Set.of("interaction","min-samples"));
            List<Path> excludes = new ArrayList<>();
            List<String> opts = new ArrayList<>();
            for (int i = 0; i < args.length; i++) {
                String arg = args[i];
                if (arg.equals("--exclude-samples")) {
                    if (++i == args.length || args[i].startsWith("--")) throw new IllegalArgumentException("Provide an ID_1 list after --exclude-samples");
                    excludes.add(Path.of(args[i]).toAbsolutePath().normalize());
                } else {
                    opts.add(arg);
                    if (arg.equals("--hwe")) opts.add("true");
                }
            }
            var options = FollowupSupport.options(opts.toArray(String[]::new), allowed);
            return VariantScoreAnalysis.execute("snptest", op, options, out, err,
                    (dir,m,w) -> execute(op, options, excludes, dir, m, w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See snptest " + op + " --help."); return 2;
        }
    }

    private static String name(String value) throws IOException {
        if (value.isBlank() || value.startsWith("-") || value.matches(".*\\s.*"))
            throw new IOException("Provide nonempty Oxford column names without whitespace or option prefixes");
        return value;
    }

    private static void execute(String op, Map<String,String> o, List<Path> exclude, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String runtime = o.getOrDefault("snptest", System.getenv("SNPTEST_BIN"));
        if (runtime == null || runtime.isBlank()) throw new VariantScoreAnalysis.Unavailable(SETUP);
        Path exe = Path.of(runtime).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe) || !SHA.equals(FollowupSupport.hash(exe)))
            throw new VariantScoreAnalysis.Unavailable("Missing, nonexecutable or unrecognized binary. " + SETUP);
        List<String> formats = FORMATS.stream().filter(o::containsKey).toList();
        if (formats.size() != 1) throw new IOException("Choose one original input using --gen, --bgen or --vcf");
        String format = formats.get(0);
        Path gen = Path.of(FollowupSupport.required(o,format)).toAbsolutePath().normalize();
        Path sample = Path.of(FollowupSupport.required(o,"sample")).toAbsolutePath().normalize();
        String phenotype = name(FollowupSupport.required(o,"pheno"));
        int timeout = FollowupSupport.integer(o,"timeout-seconds",3600,1,604800);
        var inputs = new LinkedHashMap<Path,String>();
        var files = new ArrayList<>(List.of(gen, sample));
        files.addAll(exclude);
        for (Path p : files) {
            if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing Oxford input " + p);
            inputs.put(p, FollowupSupport.hash(p));
        }
        String method = op.substring(0, op.indexOf('-'));
        var cmd = new ArrayList<>(List.of(exe.toString(), "-data", gen.toString(), sample.toString(),
                "-frequentist", "1", "-method", method, "-pheno", phenotype));
        if (o.containsKey("covariates")) {
            List<String> covs = SnptestInputs.covariates(o.get("covariates"));
            if (covs.isEmpty()) throw new IOException("Supply at least one covariate name or omit --covariates");
            cmd.add("-cov_names");
            for (String cov : covs) cmd.add(name(cov));
        }
        if (o.containsKey("min-samples"))
            cmd.addAll(List.of("-lower_sample_limit", Integer.toString(FollowupSupport.integer(o,"min-samples",100,1,Integer.MAX_VALUE))));
        if (o.containsKey("interaction")) cmd.addAll(List.of("-interaction", name(o.get("interaction"))));
        if (o.containsKey("gp-field") || format.equals("vcf"))
            cmd.addAll(List.of("-genotype_field", name(o.getOrDefault("gp-field","GP"))));
        if (o.containsKey("chromosome"))
            cmd.addAll(List.of("-assume_chromosome", Integer.toString(FollowupSupport.integer(o,"chromosome",1,1,22))));
        if (o.containsKey("minimum-predictor-count")) {
            double count = FollowupSupport.number(o,"minimum-predictor-count",1);
            if (count < 0) throw new IOException("Minimum predictor count must be nonnegative");
            cmd.addAll(List.of("-minimum_predictor_count", Double.toString(count)));
        }
        if (o.containsKey("hwe")) cmd.add("-hwe");
        if (!exclude.isEmpty()) {
            cmd.add("-exclude_samples");
            for (Path path : exclude) cmd.add(path.toString());
        }
        m.put("original_release","Oxford SNPTEST 2.5.6"); m.put("original_executable_sha256", SHA);
        m.put("method",method); m.put("model","frequentist additive"); m.put("genotype_format",format);
        m.put("genotype_sha256",inputs.get(gen)); m.put("sample_sha256",inputs.get(sample));
        m.put("excluded_id_files_sha256",exclude.stream().map(inputs::get).toList());
        Path result = dir.resolve("associations.out"), log = dir.resolve("original.log"), screen = dir.resolve("screen.log");
        cmd.addAll(List.of("-o", result.toAbsolutePath().toString(), "-log", log.toAbsolutePath().toString()));
        Process process;
        try {
            process = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(screen.toFile()).start();
        } catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch the original binary. " + SETUP); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("SNPTEST exceeded --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String detail;
            try (var file = new RandomAccessFile(screen.toFile(), "r")) {
                file.seek(Math.max(0, file.length()-1800));
                byte[] tail = new byte[(int)(file.length()-file.getFilePointer())]; file.readFully(tail);
                detail = new String(tail, java.nio.charset.StandardCharsets.UTF_8).strip();
            }
            if (detail.contains("error while loading shared libraries"))
                throw new VariantScoreAnalysis.Unavailable(detail + ". Install the named system library and rerun");
            throw new IOException("SNPTEST exited " + process.exitValue() + ". " + detail);
        }
        if (!Files.isRegularFile(result) || Files.size(result) == 0)
            throw new IOException("SNPTEST returned without an association table. Check genotype format, selected columns and options");
        inspectTable(result, m, warnings);
        for (var entry : inputs.entrySet())
            if (!entry.getValue().equals(FollowupSupport.hash(entry.getKey()))) throw new IOException("Input changed during association analysis: " + entry.getKey());
        if (!SHA.equals(FollowupSupport.hash(exe))) throw new IOException("Original executable changed during analysis");
    }
    /** Preserve Oxford's rows while surfacing variant-level no-result records. */
    static void inspectTable(Path result, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int rows = 0, missing = 0, pvalue = -1;
        boolean header = false;
        try (var reader = Files.newBufferedReader(result)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                if (!header) {
                    var names = List.of(line.strip().split("\\s+"));
                    if (!names.contains("rsid") || !names.contains("alleleA") || !names.contains("alleleB"))
                        throw new IOException("Unexpected column header in original association table");
                    pvalue = names.indexOf("frequentist_add_pvalue");
                    header = true;
                    continue;
                }
                rows++;
                if (pvalue >= 0) {
                    String[] fields = line.strip().split("\\s+", pvalue+2);
                    double value = Double.NaN;
                    if (pvalue < fields.length) {
                        try { value = Double.parseDouble(fields[pvalue]); }
                        catch (NumberFormatException ignored) { /* Preserve an upstream missing token in the raw table. */ }
                    }
                    if (!(value >= 0 && value <= 1)) missing++;
                }
            }
        }
        if (!header) throw new IOException("Original association table has no header");
        manifest.put("original_rows", rows);
        if (rows == 0) warnings.add("SNPTEST emitted an empty association table. Check the selected samples and predictors.");
        if (pvalue < 0) {
            warnings.add("SNPTEST omitted the frequentist_add_pvalue field. Inspect associations.out and the model log before interpreting the analysis.");
        } else {
            manifest.put("rows_without_valid_additive_test_pvalue", missing);
            if (missing > 0) warnings.add(missing + " of " + rows + " original variant rows lack a valid additive-test p-value. Inspect original comments, case/control counts, predictor counts and convergence before using these results.");
        }
    }

}
