/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;

/** Retrospective analysis of paired human tumour and normal depth measurements. */
final class HlaCopyCli {
    private HlaCopyCli() {}

    private static final String HELP="""
            hla-copy estimate --coverage depths.tsv --pairs sites.tsv --region NAME --allele1 ID --allele2 ID
              --purity FRACTION --ploidy NUMBER --normal-total N --tumor-total N [--min-depth 10]
              [--sequenza-minor INTEGER] --out NEW
            hla-copy review --input HLAlossPrediction_CI.xls --out NEW
            Native LOHHLA statistics for prepared measurements and P137 candidate review.
            Read the input formats and restrictions in docs/literature/hla-copy.md.
            No alignment, typing, final adjudication or clinical interpretation.
            SKIP3 restore missing inputs. FAIL2 check data. NO_RESULT check coverage and evidence.
            Read WARNINGS.md and analysis-status.json even after success.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var opts=options(Arrays.copyOfRange(args,1,args.length),switch (mode) {
                case "estimate" -> Set.of("coverage","pairs","region","allele1","allele2","purity","ploidy",
                        "normal-total","tumor-total","min-depth","sequenza-minor","out");
                case "review" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Unknown hla-copy command");
            });
            return VariantScoreAnalysis.execute("hla-copy",mode,Map.of("out",required(opts,"out")),out,err,
                    (dir,meta,warnings)->{
                warnings.add("Research only. Keep sample files private. Typing, alignment and clinical "
                        +"interpretation are skipped. Review discordant candidates manually.");
                if (mode.equals("review")) {
                    Pin input=input(opts,"input");
                    meta.put("input_sha256",input.sha256());
                    HlaCopyReview.run(input.path(),dir,meta,warnings);
                    input.check();
                } else {
                    Pin coverage=input(opts,"coverage"),pairs=input(opts,"pairs");
                    meta.put("coverage_sha256",coverage.sha256());
                    meta.put("pairs_sha256",pairs.sha256());
                    var model=new HlaCopyModel(opts);
                    model.estimate(coverage.path(),pairs.path(),dir,meta,warnings);
                    HlaCopyReview.run(dir.resolve("prediction.tsv"),dir,meta,warnings);
                    coverage.check();
                    pairs.check();
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check hla-copy --help and use a fresh directory.");
            return 2;
        }
    }

    static String label(String key,Map<String,String> opts) throws IOException {
        String text=required(opts,key);
        if (text.equals("NA") || !text.matches("[a-zA-Z0-9_][a-zA-Z0-9_.*:+/-]*"))
            throw new IOException("Invalid identifier for "+key);
        return text;
    }
}
