/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class BgenWriterCli {
    static final String HELP =
            """
bgen-writer write --samples FILE --variants FILE --probabilities FILE --out NEW
  [--bits 8] [--compression zstd|zlib|none] [--quantization upstream|simplex] [--metadata TEXT]
  Samples TSV: sample_id. Variant TSV: variant_id,rsid,chromosome,position,allele1,allele2.
  GP TSV: variant_id,sample_id,p11,p12,p22 in variant-major, sample-minor order. Three NA values encode missing.
bgen-writer impairment (--scores WIDE.tsv | --burdens burdens.tsv) --genes FILE --out NEW
  WIDE: sample_id then ordered source gene IDs. Genes: gene_id,ensembl_id,chromosome,start,end.
  Give 0-based half-open gene intervals. With --burdens use --repeat N (default -1, final repeat) or --average-repeats true.
  Writes data.bgen, data.bgen.bgi and data.sample. First-allele A dosage = 2 x score before quantization.
  See docs/literature/bgen-python/NATIVE.md.
""";
    private static final Set<String> GENERIC =
            Set.of(
                    "samples",
                    "variants",
                    "probabilities",
                    "out",
                    "bits",
                    "compression",
                    "quantization",
                    "metadata");
    private static final Set<String> STUDY =
            Set.of("scores", "burdens", "genes", "out", "repeat", "average-repeats");
    private static final Set<String> ORIGINAL =
            Set.of("write-original", "read-original", "impairment-original");

    private BgenWriterCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            out.print(BgenWriterOriginal.HELP);
            out.print(BgenDeepRvatOriginal.HELP);
            return 0;
        }
        String op = args[0];
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (ORIGINAL.contains(op)) return BgenWriterOriginal.run(op, tail, out, err);
        if (op.equals("deeprvat-original")) return BgenDeepRvatOriginal.run(tail, out, err);
        boolean study = op.equals("impairment");
        if (!study && !op.equals("write")) {
            err.println("FAIL2. Use bgen-writer --help for supported operations.");
            return 2;
        }
        if (tail.length == 0
                || tail.length == 1 && Set.of("-h", "--help", "help").contains(tail[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(tail, study ? STUDY : GENERIC);
            return VariantScoreAnalysis.execute(
                    "bgen-writer",
                    op,
                    opts,
                    out,
                    err,
                    (dir, meta, warnings) -> {
                        var files = new LinkedHashMap<String, Path>();
                        for (String key :
                                study
                                        ? List.of("genes")
                                        : List.of("samples", "variants", "probabilities"))
                            files.put(key, Path.of(FollowupSupport.required(opts, key)));
                        boolean longFormat = opts.containsKey("burdens");
                        if (study) {
                            if (longFormat == opts.containsKey("scores"))
                                throw new IOException(
                                        "Supply exactly one of --scores or --burdens");
                            String key = longFormat ? "burdens" : "scores";
                            files.put(key, Path.of(FollowupSupport.required(opts, key)));
                        }
                        var hashes = new LinkedHashMap<String, String>();
                        for (var e : files.entrySet())
                            hashes.put(e.getKey(), FollowupSupport.hash(e.getValue()));
                        meta.put("input_sha256", hashes);
                        meta.put("layout", 2);
                        meta.put("ploidy", 2);
                        meta.put("phased", false);
                        meta.put("alleles_per_variant", 2);
                        if (study) {
                            boolean average = FollowupSupport.bool(opts, "average-repeats", false);
                            if (!longFormat
                                    && (opts.containsKey("average-repeats")
                                            || opts.containsKey("repeat")))
                                throw new IOException("Repeat selection applies only to --burdens");
                            if (average && opts.containsKey("repeat"))
                                throw new IOException("Choose one repeat or the average");
                            var genes = BgenWriterInput.genes(files.get("genes"));
                            BgenImpairment.write(
                                    files.get(longFormat ? "burdens" : "scores"),
                                    longFormat,
                                    genes,
                                    FollowupSupport.integer(
                                            opts,
                                            "repeat",
                                            -1,
                                            Integer.MIN_VALUE,
                                            Integer.MAX_VALUE),
                                    average,
                                    dir,
                                    meta,
                                    warnings);
                            meta.put("compression", "zstd");
                            meta.put("bits", 16);
                            meta.put("allele1", "A");
                            meta.put("allele2", "C");
                            meta.put("bgen_metadata", BgenImpairment.METADATA);
                        } else generic(dir, opts, files, meta);
                        for (var e : files.entrySet())
                            if (!hashes.get(e.getKey()).equals(FollowupSupport.hash(e.getValue())))
                                throw new IOException("Input changed while writing: " + e.getKey());
                    });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See bgen-writer --help.");
            return 2;
        }
    }

    private static void generic(
            Path out, Map<String, String> opts, Map<String, Path> files, Map<String, Object> meta)
            throws Exception {
        List<String> samples = BgenWriterInput.samples(files.get("samples"));
        var variants = BgenWriterInput.variants(files.get("variants"));
        int bits = FollowupSupport.integer(opts, "bits", 8, 1, 32);
        String compression = opts.getOrDefault("compression", "zstd");
        String method = opts.getOrDefault("quantization", "upstream");
        if (!Set.of("upstream", "simplex").contains(method))
            throw new IOException("Use --quantization upstream or simplex");
        try (var rows =
                BgenWriterInput.open(
                        files.get("probabilities"), "variant_id\tsample_id\tp11\tp12\tp22")) {
            long missing =
                    BgenLayout2.write(
                            out.resolve("data.bgen"),
                            samples,
                            variants,
                            opts.getOrDefault("metadata", ""),
                            bits,
                            compression,
                            method.equals("simplex"),
                            (j, block) -> {
                                String id = variants.get(j).id();
                                for (String sample : samples) {
                                    String[] v = BgenWriterInput.fields(rows.readLine());
                                    if (v.length != 5 || !id.equals(v[0]) || !sample.equals(v[1]))
                                        throw new IOException(
                                                "Expected ordered probability row for variant "
                                                        + id
                                                        + " and sample "
                                                        + sample);
                                    try {
                                        block.add(
                                                BgenWriterInput.probability(v[2]),
                                                BgenWriterInput.probability(v[3]),
                                                BgenWriterInput.probability(v[4]));
                                    } catch (IOException | NumberFormatException invalid) {
                                        throw new IOException(
                                                "Variant "
                                                        + id
                                                        + ", sample "
                                                        + sample
                                                        + ". "
                                                        + invalid.getMessage(),
                                                invalid);
                                    }
                                }
                            });
            if (rows.readLine() != null)
                throw new IOException(
                        "Extra probability rows after all declared variants and samples");
            meta.put("samples", samples.size());
            meta.put("variants", variants.size());
            meta.put("missing_genotypes", missing);
            meta.put("bits", bits);
            meta.put("compression", compression);
            meta.put("quantization", method);
        }
    }
}
