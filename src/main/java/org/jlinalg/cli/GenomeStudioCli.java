/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class GenomeStudioCli {
    private GenomeStudioCli() {}

    private static final String HELP = """
            genomestudio plink-report --report FinalReport.txt[.gz] --out NEW
              [--strand top|forward] [--map coordinates.map] [--fam samples.fam]
              [--exclude-markers zeroed-ids.txt] [--sample-column "Sample ID"]
            Exports called genotypes to genotypes.ped and genotypes.map.
            Use --report-list PATHS instead of --report to combine multiple text or CSV exports.
            Select the matching Allele1 and Allele2 columns in the Final Report wizard.
            Supply Chr and Position columns or a four-column PLINK MAP on the same build.
            A FAM file supplies family/sex/phenotype fields and selects matching sample IDs.
            The default strand is Illumina TOP. Forward is the assay's Forward designation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("plink-report")) {
                throw new IllegalArgumentException("Unknown GenomeStudio operation " + args[0]);
            }
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("report", "report-list", "out", "strand", "map", "fam", "exclude-markers", "sample-column"));
            return VariantScoreAnalysis.execute("genomestudio", "plink-report", options, out, err,
                    (directory, manifest, warnings) -> GenomeStudioReport.export(options, directory, manifest, warnings));
        } catch (IllegalArgumentException invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See genomestudio --help.");
            return 2;
        }
    }
}
