/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** SNP annotations, LD scores and cell-type enrichment from CELLECT 1.3.0. */
final class CellectCli {
    private CellectCli() {}
    static final String VERSION = "1.3.0";
    static final String RESOURCE = "/org/jlinalg/omics/cellect/workflow.py";
    private static final Set<String> COMMON = Set.of("out", "reference", "python", "runtime", "timeout-seconds");
    private static final Map<String, Set<String>> OPERATIONS = Map.of(
            "map-genes", Set.of("specificity", "gene-coordinates", "gene-map", "features"),
            "annotate", Set.of("specificity", "chrom", "window-kb", "backend", "bim", "chrom-sizes", "gene-coordinates"),
            "ld-scores", Set.of("specificity", "chrom", "window-kb", "threads"),
            "prioritize", Set.of("specificity", "ld-scores", "window-kb", "threads", "sumstats"));
    private static final String HELP = """
            cellect map-genes --specificity esmu.tsv.gz --reference DIR --out NEW [--features GEO-features.tsv.gz]
            cellect annotate --specificity ES.csv[.gz] --chrom 1..22 --reference DIR --out NEW
            cellect ld-scores --specificity ES.csv[.gz] --chrom 1..22 --reference DIR --out NEW
            cellect prioritize --specificity ES.csv[.gz] --sumstats GWAS.sumstats.gz --reference DIR --out NEW
            cellect prioritize --ld-scores DIR --sumstats GWAS.sumstats.gz --reference DIR --out NEW

            annotate defaults to Java. Use --backend original for CELLECT 1.3.0.
            Supply a CELLECT gene-by-cell-type CSV or the esmu.tsv.gz written by cellex.
            map-genes uses the release gene coordinates and gene map. Override with --gene-coordinates and --gene-map.
            It writes specificity.csv and a crosswalk.tsv decision for every source gene.
            Supply release-matched Ensembl IDs. The default gene window is 100 kb on either side.
            For annotate, --gene-coordinates FILE, --chrom-sizes FILE and --bim FILE can replace reference files individually.
            --reference or CELLECT_REFERENCE identifies the directory containing data/shared and data/ldsc.
            ld-scores prepares one chromosome for reuse. Prioritization requires all 22 autosomes.
            The original runtime supports --runtime DIR (or CELLECT_RUNTIME), --python EXE and --timeout-seconds N.
            Set --threads N for the original LD/enrichment workflows. See docs/literature/cellect/WORKFLOW.md.
            A missing input or runtime returns SKIP3. Invalid inputs or an unreportable fit return FAIL2.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        try {
            if (!OPERATIONS.containsKey(operation))
                throw new IllegalArgumentException("Choose map-genes, annotate, ld-scores or prioritize.");
            Set<String> allowed = new HashSet<>(COMMON);
            allowed.addAll(OPERATIONS.get(operation));
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            String destination = FollowupSupport.required(options, "out");
            int[] exit = {2};
            FollowupSupport.externalTransaction(options, "cellect " + operation, (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                Path results = work.resolve("results");
                List<String> warnings = new ArrayList<>();
                String status = "failed";
                try {
                    boolean nativeBackend = checkOptions(operation, options);
                    manifest.put("cellect_version", VERSION);
                    manifest.put("backend", nativeBackend ? "native" : "original");
                    Map<Path,String> hashes = new LinkedHashMap<>();
                    Map<String,String> resolved = resolveInputs(operation, options, hashes);
                    Map<String,String> inputs = new LinkedHashMap<>();
                    hashes.forEach((path, hash) -> inputs.put(path.toString(), hash));
                    manifest.put("input_sha256", inputs);
                    if (resolved.containsKey("specificity")) {
                        Path matrix = CellectGeneMap.sourceCsv(Path.of(resolved.get("specificity")), work);
                        resolved.put("specificity", matrix.toString());
                    }
                    if (operation.equals("map-genes")) CellectGeneMap.run(Path.of(resolved.get("specificity")),
                            Path.of(resolved.get("gene-coordinates")), Path.of(resolved.get("gene-map")),
                            resolved.containsKey("features") ? Path.of(resolved.get("features")) : null, results);
                    else if (nativeBackend) annotate(resolved, results);
                    else CellectRuntime.execute(operation, resolved, work, dir.resolve("original.log"), manifest);
                    status = CellectRuntime.checkResults(operation, results, warnings);
                    if (!nativeBackend) CellectRuntime.verifyOriginalProducts(results);
                    RegenieRuntime.verify(hashes);
                    Files.move(results, dir.resolve("results"));
                    exit[0] = status.equals("unreportable") ? 2 : 0;
                    if (exit[0] == 2) warnings.add(0, "FAIL2. This analysis has no reportable estimate. Inspect results/run.json and the warnings below.");
                } catch (CellectRuntime.Unavailable e) {
                    exit[0] = 3;
                    status = "skipped";
                    warnings.add(0, "SKIP3. " + e.getMessage());
                } catch (IOException | UncheckedIOException | IllegalArgumentException | IllegalStateException e) {
                    exit[0] = 2;
                    status = "failed";
                    warnings.add(0, "FAIL2. " + e.getMessage() + " Correct the reported input or runtime problem and retry in a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", status);
                if (!warnings.isEmpty()) {
                    Files.write(dir.resolve("WARNINGS.md"), warnings);
                    warnings.forEach(err::println);
                }
            });
            if (exit[0] == 0) out.println("Wrote CELLECT " + operation + " results to " + Path.of(destination, "results"));
            return exit[0];
        } catch (Exception e) {
            err.println("CELLECT FAIL2. " + e.getMessage() + " See cellect --help.");
            return 2;
        }
    }

    private static boolean checkOptions(String operation, Map<String,String> options) {
        boolean annotate = operation.equals("annotate");
        boolean nativeBackend = operation.equals("map-genes") || annotate && options.getOrDefault("backend", "native").equals("native");
        if (annotate && !Set.of("native", "original").contains(options.getOrDefault("backend", "native")))
            throw new IllegalArgumentException("Choose --backend native or original.");
        if (nativeBackend && List.of("runtime","python","timeout-seconds").stream().anyMatch(options::containsKey))
            throw new IllegalArgumentException("Python, runtime and timeout options apply to original operations.");
        if (operation.equals("prioritize")) {
            FollowupSupport.required(options, "sumstats");
            if (options.containsKey("specificity") == options.containsKey("ld-scores"))
                throw new IllegalArgumentException("Supply exactly one of --specificity and --ld-scores.");
            if (options.containsKey("ld-scores") && options.containsKey("window-kb"))
                throw new IllegalArgumentException("The supplied LD scores already encode their gene window.");
        } else if (operation.equals("map-genes")) {
            FollowupSupport.required(options, "specificity");
        } else {
            FollowupSupport.required(options, "chrom");
            FollowupSupport.integer(options, "chrom", 0, 1, 22);
            FollowupSupport.required(options, "specificity");
        }
        FollowupSupport.integer(options, "window-kb", 100, 0, Integer.MAX_VALUE / 1000);
        FollowupSupport.integer(options, "threads", 1, 1, 22);
        FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        return nativeBackend;
    }

    private static Map<String,String> resolveInputs(String operation, Map<String,String> options, Map<Path,String> hashes)
            throws IOException {
        var resolved = new LinkedHashMap<>(options);
        String ref = options.getOrDefault("reference", System.getenv("CELLECT_REFERENCE"));
        if (ref != null && !ref.isBlank()) resolved.put("reference", Path.of(ref).toAbsolutePath().normalize().toString());
        if (operation.equals("map-genes")) {
            if (resolved.containsKey("reference")) {
                Path base = Path.of(resolved.get("reference"));
                resolved.putIfAbsent("gene-coordinates", base.resolve("data/shared/gene_coordinates.GRCh37.ensembl_v91.txt").toString());
                resolved.putIfAbsent("gene-map", base.resolve("data/maps/Homo_sapiens.GRCh38.ens_v90.ensembl2gene_name_version.txt").toString());
            }
            if (!resolved.containsKey("gene-coordinates") || !resolved.containsKey("gene-map"))
                throw new CellectRuntime.Unavailable("Supply --reference DIR or both --gene-coordinates and --gene-map for the CELLECT identifier crosswalk.");
        } else if (operation.equals("annotate")) {
            if (resolved.containsKey("reference")) {
                Path base = Path.of(resolved.get("reference"));
                resolved.putIfAbsent("gene-coordinates", base.resolve("data/shared/gene_coordinates.GRCh37.ensembl_v91.txt").toString());
                resolved.putIfAbsent("chrom-sizes", base.resolve("data/ldsc/GRCh37-chr-sizes.txt").toString());
                resolved.putIfAbsent("bim", base.resolve("data/ldsc/1000G_EUR_Phase3_plink/1000G.EUR.QC." + Integer.parseInt(options.get("chrom")) + ".bim").toString());
            }
            for (String key : List.of("bim", "gene-coordinates", "chrom-sizes"))
                if (!resolved.containsKey(key)) throw new CellectRuntime.Unavailable("Supply --reference DIR or the missing --" + key + " file. See docs/literature/cellect/WORKFLOW.md.");
        } else {
            if (!resolved.containsKey("reference")) throw new CellectRuntime.Unavailable("Restore the CELLECT reference data and supply --reference DIR or CELLECT_REFERENCE.");
            resolveDirectory(resolved, "reference");
        }
        if (resolved.containsKey("ld-scores")) resolveDirectory(resolved, "ld-scores");
        for (String key : List.of("specificity","sumstats","gene-coordinates","chrom-sizes","bim","gene-map","features")) {
            if (!resolved.containsKey(key)) continue;
            Path path = Path.of(resolved.get(key));
            if (!Files.isRegularFile(path) || !Files.isReadable(path))
                throw new CellectRuntime.Unavailable("Restore the readable --" + key + " file at " + path + " and retry.");
            path = path.toRealPath();
            resolved.put(key, path.toString());
            if (!hashes.containsKey(path)) hashes.put(path, FollowupSupport.hash(path));
        }
        return resolved;
    }

    private static void resolveDirectory(Map<String,String> options, String key) throws IOException {
        Path directory = Path.of(options.get(key));
        if (!Files.isDirectory(directory) || !Files.isReadable(directory))
            throw new CellectRuntime.Unavailable("Restore the readable --" + key + " directory at " + directory + " and retry.");
        options.put(key, directory.toRealPath().toString());
    }

    private static void annotate(Map<String,String> opts, Path results) throws IOException {
        var summary = org.jlinalg.omics.CellectAnnotation.run(Path.of(opts.get("specificity")),
                Path.of(opts.get("gene-coordinates")), Path.of(opts.get("chrom-sizes")), Path.of(opts.get("bim")),
                Integer.parseInt(opts.get("chrom")), Integer.parseInt(opts.getOrDefault("window-kb","100")), results);
        Map<String,Object> run = new LinkedHashMap<>();
        run.put("operation", "annotate");
        run.put("version", VERSION);
        run.put("backend", "native");
        run.put("status", summary.warnings().isEmpty() ? "completed" : "completed-with-warnings");
        run.put("variants", summary.variants());
        run.put("annotations", summary.annotations());
        run.put("specificity_genes", summary.specificityGenes());
        run.put("matched_genes", summary.matchedGenes());
        run.put("overlaps", summary.overlaps());
        run.put("warnings", summary.warnings());
        Files.writeString(results.resolve("run.json"), RegenieRuntime.json(run) + "\n");
    }
}
