/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Native MutPanning input and post-significance stages for IntOGen. */
final class IntogenMutPanning {
    private IntogenMutPanning() {}
    static final String HELP = """
        intogen mutpanning-prepare --vep COHORT.tsv --chain hg38ToHg19.over.chain.gz --out NEW
        intogen mutpanning-filter --raw SignificanceCOHORT.txt --filter-dir SignificanceFilter
            (--masked MaskedPositionsCOHORT.txt | --query Query.fa --pslx OutputBLAT.txt
             --cohort COHORT [--uniform true|false]) --out NEW
        Supply original raw significance and completed BLAT evidence from the same run.
        These stages do not run the MutPanning significance model or BLAT.
        """;

    static void hashReferences(Map<String,String> opts, Map<String,String> hashes) throws IOException {
        if (!opts.containsKey("filter-dir")) return;
        Path dir = Path.of(FollowupSupport.required(opts, "filter-dir")).toAbsolutePath().normalize();
        for (String name : List.of("ApprovedSymbols.txt", "BlackList.txt", "census.csv")) {
            Path path = dir.resolve(name);
            if (!Files.isRegularFile(path)) throw new NoSuchFileException("Missing MutPanning reference " + path);
            hashes.put(path.toString(), FollowupSupport.hash(path));
        }
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path products) throws IOException {
        var warnings = new ArrayList<String>();
        var result = new LinkedHashMap<String,Object>();
        result.put("workflow", "IntOGen v2023");
        result.put("significance_model_run", false);
        result.put("blat_run", false);
        if (op.equals("mutpanning-prepare")) {
            result.put("preparation", IntogenMutPanningInputs.run(IntogenCli.file(opts, "vep"),
                    IntogenCli.file(opts, "chain"), products, warnings));
        } else {
            Path raw = IntogenCli.file(opts, "raw");
            Path reference = Path.of(FollowupSupport.required(opts, "filter-dir")).toAbsolutePath().normalize();
            Path masked;
            if (opts.containsKey("masked")) {
                for (String key : List.of("query", "pslx", "cohort", "uniform"))
                    if (opts.containsKey(key)) throw new IOException("Use either --masked or the query and PSLX route");
                masked = IntogenCli.file(opts, "masked");
                warnings.add("Using the supplied mask. Verify that BLAT finished for this cohort and model. No alignments were checked.");
            } else {
                if (!opts.containsKey("query") || !opts.containsKey("pslx"))
                    throw new NoSuchFileException("Supply a completed --masked file or --query and --pslx with --cohort. Do not assume an empty mask");
                result.put("alignment_filter", IntogenMutPanningMask.run(IntogenCli.file(opts, "query"),
                        IntogenCli.file(opts, "pslx"), FollowupSupport.required(opts, "cohort"),
                        FollowupSupport.bool(opts, "uniform", false), products, warnings));
                masked = products.resolve("masked.tsv");
            }
            var summary = new LinkedHashMap<>(IntogenMutPanningFilter.run(raw, masked, reference, products, warnings));
            summary.remove("warnings");
            result.put("filter", summary);
        }
        result.put("warnings", warnings);
        return result;
    }
}
