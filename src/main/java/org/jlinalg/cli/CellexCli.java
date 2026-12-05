/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class CellexCli {
    private CellexCli() {}
    private static final String HELP = """
            cellex specificity --counts counts.mtx[.gz] --genes genes.tsv[.gz] --cells cells.tsv[.gz] --out NEW_DIR
                [--engine auto|hybrid|original] [--python EXECUTABLE] [--dtype float32|float64]
                [--remove-non-expressed true|false] [--normalize true|false] [--anova true|false] [--timeout-seconds 86400]
            cellex prepare --counts counts.mtx[.gz] --genes genes.tsv[.gz] --cells cells.tsv[.gz] --out NEW_DIR
                [--python EXECUTABLE] [--dtype float32|float64] [--remove-non-expressed true|false] [--normalize true|false] [--anova true|false]
            cellex score --summaries PREPARED_DIRECTORY --out NEW_DIR [--dtype float32|float64]
            Auto and hybrid run CELLEX 1.2.2 preprocessing followed by all four Java specificity estimators.
            Original runs the release for both steps. Prepare saves sufficient statistics for repeated use.
            Score runs entirely in Java. Supply --dtype if the input has no original run.json.
            Genes require gene_id in matrix row order. Cells require cell_id and cell_type in matrix column order.
            See docs/literature/cellex/WORKFLOW.md for numerical validation and installation.
            """;
    private static final List<String> RESULTS;
    private static final List<String> SUMMARIES = List.of("mean","mean_null","variance","variance_null",
            "n_nonzero","n_nonzero_null","n_cells_per_anno","n_cells_per_anno_null","overall_mean","overall_nonzero");
    static {
        var keys = new ArrayList<>(List.of("esmu","essd"));
        for (String method : List.of("det","ep","ges","nsi")) {
            for (String value : List.of("esw","esw_null","pvals","esw_s")) keys.add(method+"."+value);
        }
        RESULTS = List.copyOf(keys);
    }

    private record Config(boolean normalize,boolean anova,boolean removeNonExpressed) {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String op = args[0];
            Set<String> allowed = switch (op) {
                case "score" -> Set.of("summaries","dtype","out");
                case "prepare" -> Set.of("counts","genes","cells","out","python","dtype","normalize","anova","remove-non-expressed","timeout-seconds");
                case "specificity" -> Set.of("counts","genes","cells","out","python","dtype","normalize","anova","remove-non-expressed","timeout-seconds","engine");
                default -> throw new IllegalArgumentException("Expected cellex specificity, prepare or score");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            String engine = op.equals("score") ? "native" : op.equals("prepare") ? "original" : opts.getOrDefault("engine","auto");
            if (op.equals("specificity") && !Set.of("auto","hybrid","original").contains(engine)) {
                throw new IllegalArgumentException("Use --engine auto, hybrid or original with counts. Use cellex score for Java-only scoring of prepared summaries.");
            }
            String dtype = opts.getOrDefault("dtype","float32");
            validateDtype(dtype);
            var config = new Config(FollowupSupport.bool(opts,"normalize",true),FollowupSupport.bool(opts,"anova",true),
                    FollowupSupport.bool(opts,"remove-non-expressed",true));
            int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
            String python = FollowupSupport.executable(opts.getOrDefault("python",defaultPython()));
            int[] code = {2};
            FollowupSupport.externalTransaction(opts,"cellex-"+op,(dest,manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dest,".cellex-"), produced = work.resolve("produced");
                manifest.put("source_version","1.2.2");
                manifest.put("source_commit","5b41b0505c734da42dc1b694b4f8aa46712ac9a8");
                manifest.put("engine_used",engine.equals("auto") ? "hybrid" : engine);
                try {
                    if (op.equals("score")) {
                        Path summaries = input(opts,"summaries");
                        String effective = summaryDtype(summaries,opts.get("dtype"));
                        manifest.put("summary_file_sha256",hashSummaries(summaries));
                        score(summaries,produced,effective,manifest,warnings);
                        code[0] = 0;
                    } else {
                        Path counts = input(opts,"counts"), genes = input(opts,"genes"), cells = input(opts,"cells");
                        for (Path p : List.of(counts,genes,cells)) requireFile(p);
                        manifest.put("source_file_sha256",Map.of("counts",FollowupSupport.hash(counts),
                                "genes",FollowupSupport.hash(genes),"cells",FollowupSupport.hash(cells)));
                        manifest.put("settings",Map.of("dtype",dtype,"normalize",config.normalize(),"anova",config.anova(),
                                "remove_non_expressed",config.removeNonExpressed(),"null_annotation_seed",1));
                        boolean hybrid = !engine.equals("original");
                        Path originalOutput = hybrid ? work.resolve("summaries") : produced;
                        code[0] = original(counts,genes,cells,python,dtype,config,timeout,work,originalOutput,dest,hybrid || op.equals("prepare"),warnings);
                        if (code[0]==0) {
                            requireFile(originalOutput.resolve("run.json"));
                            if (hybrid) {
                                score(originalOutput,produced,dtype,manifest,warnings);
                                Files.copy(originalOutput.resolve("run.json"),produced.resolve("run.json"));
                            }
                        }
                    }
                    if (code[0]==0) {
                        for (String key : op.equals("prepare") ? SUMMARIES : RESULTS) requireFile(produced.resolve(key+".tsv.gz"));
                        try (var files = Files.list(produced)) {
                            for (Path p : files.toList()) Files.move(p,dest.resolve(p.getFileName()));
                        }
                    }
                } catch (java.nio.file.NoSuchFileException | java.nio.file.AccessDeniedException e) {
                    warnings.add("SKIP3 Supply readable matrix/annotation or summary files and a writable output directory. " + e.getMessage());
                    code[0] = 3;
                } catch (IOException | IllegalArgumentException e) {
                    warnings.add("FAIL2 Check the CELLEX inputs, axes, settings and original.log if present. " + e.getMessage());
                    code[0] = 2;
                } finally { PredictDbTraining.remove(work); }
                if (code[0]!=0) {
                    for (String key : op.equals("prepare") ? SUMMARIES : RESULTS) Files.deleteIfExists(dest.resolve(key+".tsv.gz"));
                    Files.deleteIfExists(dest.resolve("run.json"));
                }
                manifest.put("analysis_status",code[0]==0 ? "completed" : code[0]==3 ? "skipped" : "failed");
                if (!warnings.isEmpty()) {
                    String title = code[0]==0 ? "ANALYSIS WARNINGS" : code[0]==3 ? "ANALYSIS SKIPPED" : "ANALYSIS FAILED";
                    String msg = title+"\n"+String.join("\n",warnings)+"\n";
                    Files.writeString(dest.resolve("WARNINGS.md"),msg); err.print(msg);
                }
            });
            if (code[0]==0) out.println("CELLEX wrote " + (op.equals("prepare") ? "10 summary tables" : "18 specificity tables") + " to " + opts.get("out"));
            return code[0];
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt(); err.println("FAIL2 Runtime interrupted. Rerun into a new output directory.");
        } catch (Exception e) {
            err.println("FAIL2 CELLEX failed. Check the arguments and new output path. " + e.getMessage());
        }
        return 2;
    }

    private static void requireFile(Path path) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new java.nio.file.NoSuchFileException(path.toString());
    }

    private static void validateDtype(String dtype) {
        if (!Set.of("float32","float64").contains(dtype)) throw new IllegalArgumentException("Unknown --dtype " + dtype);
    }

    private static String summaryDtype(Path dir,String requested) throws IOException {
        if (!Files.isDirectory(dir)) throw new java.nio.file.NoSuchFileException(dir.toString());
        Path report = dir.resolve("run.json");
        if (!Files.exists(report)) {
            if (requested==null) throw new IOException("Supply --dtype float32 or float64 for summary files without a run.json.");
            return requested;
        }
        var loader = new org.yaml.snakeyaml.constructor.SafeConstructor(new org.yaml.snakeyaml.LoaderOptions());
        try (var input = Files.newBufferedReader(report)) {
            Object data = new org.yaml.snakeyaml.Yaml(loader).load(input);
            if (!(data instanceof Map<?,?> source) || !"1.2.2".equals(source.get("version")) ||
                    !"summaries".equals(source.get("mode")) || !(source.get("dtype") instanceof String actual)) {
                throw new IOException("Expected a CELLEX 1.2.2 preprocessing report created by cellex prepare.");
            }
            validateDtype(actual);
            if (requested!=null && !actual.equals(requested)) throw new IOException("Requested dtype differs from the prepared " + actual + " summaries.");
            return actual;
        } catch (org.yaml.snakeyaml.error.YAMLException error) {
            throw new IOException("Unable to read preprocessing run.json. Check the original report.",error);
        }
    }

    private static Map<String,String> hashSummaries(Path dir) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        for (String key : SUMMARIES) {
            Path file = dir.resolve(key+".tsv.gz");
            requireFile(file);
            hashes.put(file.getFileName().toString(),FollowupSupport.hash(file));
        }
        Path report = dir.resolve("run.json");
        if (Files.isRegularFile(report)) hashes.put("run.json",FollowupSupport.hash(report));
        Path preparedManifest = dir.resolve("manifest.yaml");
        if (Files.isRegularFile(preparedManifest)) {
            var loader = new org.yaml.snakeyaml.constructor.SafeConstructor(new org.yaml.snakeyaml.LoaderOptions());
            try (var input = Files.newBufferedReader(preparedManifest)) {
                Object data = new org.yaml.snakeyaml.Yaml(loader).load(input);
                if (!(data instanceof Map<?,?> receipt) || !"cellex-prepare".equals(receipt.get("operation")) ||
                        !"completed".equals(receipt.get("analysis_status")) ||
                        !(receipt.get("output_sha256") instanceof Map<?,?> expected) || !hashes.containsKey("run.json")) {
                    throw new IOException("Invalid CELLEX preparation manifest. Restore the complete prepared directory.");
                }
                for (var entry : hashes.entrySet()) {
                    if (!entry.getValue().equals(expected.get(entry.getKey()))) {
                        throw new IOException("Prepared file differs from its recorded SHA-256: " + entry.getKey() + ". Restore it or rerun cellex prepare.");
                    }
                }
                hashes.put("manifest.yaml",FollowupSupport.hash(preparedManifest));
            } catch (org.yaml.snakeyaml.error.YAMLException error) {
                throw new IOException("Unable to read the preparation manifest.",error);
            }
        }
        return hashes;
    }

    private static void score(Path summaries,Path output,String dtype,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var result = CellexSummaryTables.compute(summaries,dtype.equals("float32"));
        Files.createDirectory(output);
        var nonfinite = writeNative(output,result);
        manifest.put("dtype",dtype);
        manifest.put("retained_genes",result.genes().size());
        manifest.put("cell_types",result.types().size());
        manifest.put("nonfinite_by_table",nonfinite);
        if (!nonfinite.isEmpty()) warnings.add("CELLEX returned nonfinite specificity values. Inspect nonfinite_by_table, cell type sizes, variance and genes passing nominal significance before interpretation.");
    }

    private static Path input(Map<String,String> opts,String key) {
        return Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
    }

    private static String defaultPython() {
        String env = System.getenv("CELLEX_PYTHON");
        if (env != null && !env.isBlank()) return env;
        Path managed = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","cellex","1.2.2","bin","python");
        if (Files.isExecutable(managed)) return managed.toString();
        return System.getProperty("os.name").toLowerCase(java.util.Locale.ROOT).contains("windows") ? "python" : "python3";
    }

    private static int original(Path counts,Path genes,Path cells,String python,String dtype,Config config,
                                int timeout,Path work,Path tables,Path dest,boolean summaries,List<String> warnings) throws IOException,InterruptedException {
        Path script = work.resolve("workflow.py"), log = dest.resolve("original.log");
        try (var source = CellexCli.class.getResourceAsStream("/org/jlinalg/omics/cellex/workflow.py")) {
            if (source == null) throw new IOException("Packaged CELLEX bridge missing. Rebuild the application.");
            Files.copy(source,script);
        }
        var builder = new ProcessBuilder(python,"-B",script.toString(),"--counts",counts.toString(),"--genes",genes.toString(),
                "--cells",cells.toString(),"--out",tables.toString(),"--dtype",dtype,
                "--normalize",String.valueOf(config.normalize()),"--anova",String.valueOf(config.anova()),
                "--remove-non-expressed",String.valueOf(config.removeNonExpressed()),"--summaries-only",String.valueOf(summaries));
        builder.redirectErrorStream(true).redirectOutput(log.toFile());
        Process process;
        try { process = builder.start(); }
        catch (IOException e) {
            warnings.add("SKIP3 Install CELLEX 1.2.2 and set --python or CELLEX_PYTHON to the environment's Python executable. " + e.getMessage());
            return 3;
        }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("CELLEX timed out. Check original.log and --timeout-seconds.");
            if (process.exitValue()!=0 || Files.size(log)>0) {
                String message;
                try (var bytes = Files.newInputStream(log)) { message = new String(bytes.readNBytes(8192),StandardCharsets.UTF_8).strip(); }
                String action = switch (process.exitValue()) {
                    case 0 -> "Original runtime diagnostics";
                    case 3 -> "SKIP3 Check the Python environment, permissions and available RAM";
                    default -> "FAIL2 Check inputs, runtime log, available memory and the selected filters";
                };
                warnings.add(action+" (see original.log).\n"+message);
            }
            return process.exitValue()==0 ? 0 : process.exitValue()==3 ? 3 : 2;
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly(); process.waitFor();
            }
        }
    }

    private static String quote(String value) {
        return value.contains("\"") ? "\"" + value.replace("\"", "\"\"") + "\"" : value;
    }

    private static Map<String,Long> writeNative(Path tables,CellexSummaryTables.Results result) throws IOException {
        var invalid = new LinkedHashMap<String,Long>();
        for (String key : RESULTS) {
            double[][] matrix = result.tables().get(key);
            if (matrix==null || matrix.length!=result.genes().size()) throw new IOException("Incomplete CELLEX table "+key);
            long count = 0;
            try (var out = VisiumInputs.zipped(tables.resolve(key+".tsv.gz"))) {
                out.write("gene_id");
                for (String type : result.types()) { out.write('\t'); out.write(quote(type)); }
                out.write('\n');
                for (int r = 0; r < matrix.length; r++) {
                    out.write(quote(result.genes().get(r)));
                    if (matrix[r].length!=result.types().size()) throw new IOException("Incomplete CELLEX cell type axis.");
                    for (double x : matrix[r]) {
                        if (!Double.isFinite(x)) count++;
                        out.write('\t');
                        out.write(x==Double.POSITIVE_INFINITY ? "Inf" : x==Double.NEGATIVE_INFINITY ? "-Inf" : Double.toString(x));
                    }
                    out.write('\n');
                }
            }
            if (count>0) invalid.put(key,count);
        }
        return invalid;
    }
}
