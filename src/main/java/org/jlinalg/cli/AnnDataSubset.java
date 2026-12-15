/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.*;

final class AnnDataSubset {
    static final String HELP = """
            anndata subset-original --input FILE.h5ad --out NEW [--cells IDS] [--genes IDS]
              [--transpose] [--use-raw] [--chunk-size N] [--p021-autosomal]
              ID lists have one exact name per line and determine output order. --use-raw selects
              from raw.to_adata(). --chunk-size streams expression matrices in major-axis blocks.
              --p021-autosomal applies the study's gene_type and gene_chrom filter (default block
              size 500000); it retains the source raw feature axis. Annotations are held in memory.
            anndata align-reference-original --input QUERY.h5ad --reference ATLAS.h5ad --out NEW
              Align query X to the atlas variable index used in the R020 notebook. The result has
              zero-filled absent genes, a symbol column, and copies the query's obs and obsm.
            """;
    private static final Set<String> FLAGS = Set.of("transpose", "use-raw", "p021-autosomal");

    private AnnDataSubset() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        boolean align = args[0].equals("align-reference-original");
        var allowed = new HashSet<>(Set.of("input", "out", "python", "expected-version", "timeout"));
        if (align) allowed.add("reference");
        else allowed.addAll(List.of("cells", "genes", "transpose", "use-raw", "p021-autosomal", "chunk-size"));
        try {
            var normalized = new ArrayList<String>();
            for (int i = 1; i < args.length; i++) {
                String arg = args[i];
                normalized.add(arg);
                if (arg.startsWith("--") && FLAGS.contains(arg.substring(2))
                        && (i+1 == args.length || args[i+1].startsWith("--"))) normalized.add("true");
            }
            var opts = FollowupSupport.options(normalized.toArray(String[]::new), allowed);
            return VariantScoreAnalysis.execute("anndata", args[0], opts, out, err, (dir, manifest, warnings) -> {
                var request = new LinkedHashMap<String,Object>();
                var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
                var inputs = align ? List.of("input", "reference") : List.of("input", "cells", "genes");
                for (String field : inputs) {
                    if (!align && !field.equals("input") && !opts.containsKey(field)) continue;
                    var pin = AnalysisFileSupport.input(opts, field);
                    pins.put(field, pin);
                    request.put(field, pin.path().toString());
                }
                for (String field : FLAGS) {
                    String value = opts.getOrDefault(field, "false");
                    if (!"true".equals(value) && !"false".equals(value))
                        throw new IOException("--" + field + " expects true or false");
                    request.put(field, Boolean.valueOf(value));
                }
                if (Boolean.TRUE.equals(request.get("p021-autosomal"))) {
                    if (opts.containsKey("genes") || Boolean.TRUE.equals(request.get("use-raw")))
                        throw new IOException("--p021-autosomal selects genes from var; omit --genes and --use-raw");
                    request.put("chunk-size", 500000);
                }
                if (opts.containsKey("chunk-size")) {
                    int size = Integer.parseInt(opts.get("chunk-size"));
                    if (size < 1) throw new IOException("--chunk-size must be positive");
                    request.put("chunk-size", size);
                }
                var digests = new LinkedHashMap<String,String>();
                for (var e : pins.entrySet()) digests.put(e.getKey(), e.getValue().sha256());
                manifest.put("input_sha256", digests);
                AnnDataCli.runWorker("/org/jlinalg/anndata/selection.py", args[0], request,
                        dir, opts, manifest, warnings);
                for (var pin : pins.values()) pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See anndata --help.");
            return 2;
        }
    }
}
