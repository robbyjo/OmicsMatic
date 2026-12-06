/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Set;

/** Run the original iterative summit-based consensus peak procedure on named pseudobulks. */
final class PyCisTopicConsensusCli {
    private PyCisTopicConsensusCli() { }

    private static final String HELP = """
        pycistopic consensus --peaks GROUPS.tsv --chromsizes GENOME.sizes --out NEW_DIR
          [--half-width 250] [--blacklist BLACKLIST.bed] [--python PYTHON] [--timeout-seconds N]

        GROUPS.tsv has a header group and narrowpeak separated by a tab, followed by one
        MACS narrowPeak path per group. Relative paths resolve beside GROUPS.tsv.
        Genome sizes and blacklist intervals must use the same genome build and chromosome names.
        The outputs are results/consensus.bed (BED3) and results/consensus.tsv (all original columns).
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"consensus", "--help"})) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                    "peaks","chromsizes","blacklist","half-width","python","timeout-seconds","out"));
            FollowupSupport.required(options, "peaks");
            FollowupSupport.required(options, "chromsizes");
            var config = new LinkedHashMap<String,Object>();
            config.put("operation", "consensus");
            config.put("half_width", FollowupSupport.integer(options, "half-width", 250, 1, Integer.MAX_VALUE / 2));
            return PyCisTopicCli.runOriginal(options, config, List.of("peaks","chromsizes","blacklist"),
                    "consensus.py", List.of("summary.json","consensus.bed","consensus.tsv"), out, err);
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See pycistopic consensus --help.");
            return 2;
        }
    }
}
