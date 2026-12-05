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
                [--engine auto|hybrid|original|native] [--python EXECUTABLE] [--dtype float32|float64]
                [--remove-non-expressed true|false] [--normalize true|false] [--anova true|false] [--timeout-seconds 86400]
            Compute CELLEX 1.2.2 cell-type expression specificity for a gene-by-cell count matrix.
            Genes require gene_id in matrix row order. Cells require cell_id and cell_type in matrix column order.
            Auto uses original preprocessing and the Java estimators. Original calls the release for both steps.
            Native runs both steps in Java. See docs/literature/cellex/WORKFLOW.md for the numerical comparisons.
            """;
    private static final List<String> RESULTS;
    static {
        var keys = new ArrayList<>(List.of("esmu","essd"));
        for (String method : List.of("det","ep","ges","nsi")) {
            for (String value : List.of("esw","esw_null","pvals","esw_s")) keys.add(method+"."+value);
        }
        RESULTS = List.copyOf(keys);
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("specificity")) throw new IllegalArgumentException("Expected cellex specificity");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("counts","genes","cells","out",
                    "engine","python","dtype","remove-non-expressed","normalize","anova","timeout-seconds"));
            Path counts = input(opts,"counts"), genes = input(opts,"genes"), cells = input(opts,"cells");
            String engine = opts.getOrDefault("engine","auto"), dtype = opts.getOrDefault("dtype","float32");
            if (!Set.of("auto","native","hybrid","original").contains(engine)) throw new IllegalArgumentException("Unknown --engine " + engine);
            if (!Set.of("float32","float64").contains(dtype)) throw new IllegalArgumentException("Unknown --dtype " + dtype);
            var config = new CellexExpression.Options(dtype.equals("float32"),FollowupSupport.bool(opts,"normalize",true),
                    FollowupSupport.bool(opts,"anova",true),FollowupSupport.bool(opts,"remove-non-expressed",true));
            int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
            String python = FollowupSupport.executable(opts.getOrDefault("python",defaultPython()));
            int[] code = {2};
            FollowupSupport.externalTransaction(opts,"cellex-specificity",(dest,manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dest,".cellex-");
                Path tables = work.resolve("tables");
                manifest.put("source_version","1.2.2");
                manifest.put("source_commit","5b41b0505c734da42dc1b694b4f8aa46712ac9a8");
                manifest.put("engine_used",engine.equals("auto") ? "hybrid" : engine);
                manifest.put("settings",Map.of("dtype",dtype,"normalize",config.normalize(),"anova",config.anova(),
                        "remove_non_expressed",config.removeNonExpressed(),"null_annotation_seed",1));
                try {
                    for (Path p : List.of(counts,genes,cells)) {
                        if (!Files.isRegularFile(p) || !Files.isReadable(p)) {
                            throw new java.nio.file.NoSuchFileException(p.toString());
                        }
                    }
                    manifest.put("source_file_sha256",Map.of("counts",FollowupSupport.hash(counts),
                            "genes",FollowupSupport.hash(genes),"cells",FollowupSupport.hash(cells)));
                    if (engine.equals("native")) {
                        Files.createDirectory(tables);
                        var axes = CellexCounts.axes(genes,cells);
                        var result = CellexExpression.calculate(counts,axes,config);
                        var nonfinite = writeNative(tables,result);
                        manifest.put("input_cells",axes.labels().length);
                        manifest.put("input_genes",axes.genes().size());
                        manifest.put("retained_genes",result.genes().size());
                        manifest.put("removed_unexpressed",result.unexpressed());
                        manifest.put("removed_by_anova",result.anovaExcluded());
                        manifest.put("nonfinite_by_table",nonfinite);
                        if (!nonfinite.isEmpty()) warnings.add("CELLEX returned nonfinite scores. Inspect nonfinite_by_table, cell-type sizes, variance and nominally significant genes.");
                        warnings.add("The native engine uses Java numerical kernels. Use --engine original for the release's exact floating-point rankings.");
                        code[0] = 0;
                    } else {
                        boolean hybrid = !engine.equals("original");
                        Path output = hybrid ? work.resolve("summaries") : tables;
                        code[0] = original(counts,genes,cells,python,dtype,config,timeout,work,output,dest,hybrid,warnings);
                        if (code[0] == 0 && hybrid) {
                            var result = CellexSummaryTables.compute(output,config.float32());
                            Files.createDirectory(tables);
                            var nonfinite = writeNative(tables,result);
                            manifest.put("retained_genes", result.genes().size());
                            manifest.put("nonfinite_by_table", nonfinite);
                            if (!nonfinite.isEmpty()) warnings.add("CELLEX returned nonfinite specificity values. Inspect nonfinite_by_table, variance, group sizes and nominally significant genes.");
                            Files.move(output.resolve("run.json"),tables.resolve("run.json"));
                        }
                    }
                    if (code[0] == 0) {
                        for (String key : RESULTS) {
                            if (!Files.isRegularFile(tables.resolve(key+".tsv.gz"))) throw new IOException("Missing output " + key);
                        }
                        if (!engine.equals("native") && !Files.isRegularFile(tables.resolve("run.json"))) throw new IOException("Missing original runtime report.");
                        try (var files = Files.list(tables)) {
                            for (Path p : files.toList()) Files.move(p,dest.resolve(p.getFileName()));
                        }
                    }
                } catch (java.nio.file.NoSuchFileException | java.nio.file.AccessDeniedException e) {
                    warnings.add("SKIP3 Supply readable counts and annotation files and a writable destination. " + e.getMessage());
                    code[0] = 3;
                } catch (IOException | IllegalArgumentException e) {
                    warnings.add("FAIL2 Check matrix dimensions, labels, count values and preprocessing settings. " + e.getMessage());
                    code[0] = 2;
                } finally { PredictDbTraining.remove(work); }
                if (code[0] != 0) {
                    for (String key : RESULTS) Files.deleteIfExists(dest.resolve(key+".tsv.gz"));
                    Files.deleteIfExists(dest.resolve("run.json"));
                }
                manifest.put("analysis_status",code[0]==0 ? "completed" : code[0]==3 ? "skipped" : "failed");
                if (!warnings.isEmpty()) {
                    String title = code[0]==0 ? "ANALYSIS WARNINGS" : code[0]==3 ? "ANALYSIS SKIPPED" : "ANALYSIS FAILED";
                    String msg = title+"\n"+String.join("\n",warnings)+"\n";
                    Files.writeString(dest.resolve("WARNINGS.md"),msg);err.print(msg);
                }
            });
            if (code[0]==0) out.println("CELLEX produced all 18 specificity tables in " + opts.get("out"));
            return code[0];
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();err.println("FAIL2 Runtime interrupted. Rerun into a new output directory.");
        } catch (Exception e) {
            err.println("FAIL2 CELLEX failed. Check the arguments and new output path. " + e.getMessage());
        }
        return 2;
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

    private static int original(Path counts,Path genes,Path cells,String python,String dtype,CellexExpression.Options config,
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

    private static Map<String,Long> writeNative(Path tables,CellexExpression.Results result) throws IOException {
        var invalid = new LinkedHashMap<String,Long>();
        for (String key : RESULTS) {
            double[][] matrix = result.tables().get(key);
            if (matrix==null || matrix.length!=result.genes().size()) throw new IOException("Incomplete CELLEX table "+key);
            long count = 0;
            try (var out = VisiumInputs.zipped(tables.resolve(key+".tsv.gz"))) {
                out.write("gene_id\t"+String.join("\t",result.types())+"\n");
                for (int r = 0; r < matrix.length; r++) {
                    out.write(result.genes().get(r));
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
