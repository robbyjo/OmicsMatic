/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;

final class OncoKbCli {
    private OncoKbCli() {}
    private static final String HELP = """
            oncokb select-annotated --input EVENTS.tsv[.gz] --out NEW
              Select Oncogenic and Likely Oncogenic rows from an existing annotation export.
              Use --label-column COLUMN (default ONCOGENIC), --keep-labels LABEL,LABEL and --data-version RELEASE when available.
              To match a separate annotated export, specify --annotations LOOKUP.tsv[.gz] --keys COLUMN,COLUMN.
              To count distinct observed drivers by sample, add --sample-column COLUMN --event-keys COLUMN,COLUMN [--sample-roster ROSTER.tsv].
              Choose keys that identify the event, assay and tumor context for your analysis. Inspect unmatched and conflicting rows in rows.tsv.
            oncokb genie-matrix --maf MAF.tsv --samples SAMPLES.tsv --panels PANEL_GENES.tsv --genes GENES.tsv --catalogue CATALOGUE.tsv --out NEW
              Reconstruct the R017 panel-specific sample-by-gene matrices from a cohort MAF and an authorized historical gene/position catalog.
            oncokb annotate-original --input FILE --instance demo|licensed --annotator PATH --out NEW
              Choose --event-type mutation|cna|structural|fusion. The official demo covers BRAF, TP53 and ROS1.
              Licensed use requires an approved account and --token-file PATH or ONCOKB_TOKEN_FILE. Supply a private path only.
              Mutation queries support --query-type HGVSp_Short|HGVSp|HGVSg|Genomic_Change.
              Optional settings include --python PATH --tumor-type CODE --reference-genome GRCh37|GRCh38 --timeout SECONDS.
              Check WARNINGS.md and analysis-status.json. Restore missing prerequisites after SKIP3 and correct invalid inputs after FAIL2.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var allowed=switch (op) {
                case "select-annotated" -> OncoKbExport.OPTIONS;
                case "genie-matrix" -> OncoKbSelectSim.OPTIONS;
                case "annotate-original" -> OncoKbOriginal.OPTIONS;
                default -> throw new IOException("Unknown OncoKB operation "+op);
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("OncoKB",op,opts,out,err,(dir,manifest,warnings)->{
                switch (op) {
                    case "select-annotated" -> OncoKbExport.run(opts,dir,manifest,warnings);
                    case "genie-matrix" -> OncoKbSelectSim.run(opts,dir,manifest,warnings);
                    case "annotate-original" -> OncoKbOriginal.run(opts,dir,manifest,warnings);
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See oncokb --help.");
            return 2;
        }
    }
}
