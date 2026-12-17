/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class PcaProjectCli {
    private PcaProjectCli() {}
    private static final String HELP = """
            pca-project MODE --input FILE --out NEW
              fit --components K [--scaling standard|binomial|center|none]
                  Dense reference PCA. Write reference.tsv, loadings.tsv and spectrum.tsv.
              project --loadings loadings.tsv --spectrum spectrum.tsv
                  Write scores.tsv with norm2 and simple scores, oadp.tsv and diagnostics.tsv.
              adjust --spectrum spectrum.tsv
                  Supply scores.tsv from project. Use the squared norm of each full scaled row.
              product --loadings weights.tsv
                  Compute centered and scaled matrix products without requiring orthogonal weights.
            Use complete numeric TSV matrices with id first and unique feature headers.
            Weights need feature, center, scale and one or more named columns. PCA axes use PC1, PC2, ...
            Read WARNINGS.md. SKIP3 means restore missing inputs. FAIL2 means correct data or options.
            Retry in a new directory. See docs/literature/pca-project.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            Set<String> options=switch (mode) {
                case "fit" -> Set.of("input","out","components","scaling");
                case "project" -> Set.of("input","out","loadings","spectrum");
                case "adjust" -> Set.of("input","out","spectrum");
                case "product" -> Set.of("input","out","loadings");
                default -> throw new IllegalArgumentException("Choose fit, project, adjust or product");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options);
            return VariantScoreAnalysis.execute("pca-project",mode,opts,out,err,(dir,meta,warnings)->{
                Pin file=input(opts,"input");
                meta.put("input_sha256",file.sha256());
                if (mode.equals("fit")) {
                    int k=positive(opts.get("components"),"--components");
                    PcaProjectionTables.fit(file.path(),dir,k,opts.getOrDefault("scaling","standard"),meta);
                } else {
                    Pin weights=options.contains("loadings") ? input(opts,"loadings") : null;
                    Pin spectrum=options.contains("spectrum") ? input(opts,"spectrum") : null;
                    PcaProjectionTables.project(file.path(),dir,weights==null ? null : weights.path(),
                            spectrum==null ? null : spectrum.path(),meta,warnings);
                    for (var pin:List.of("loadings","spectrum")) {
                        Pin p=pin.equals("loadings") ? weights : spectrum;
                        if (p!=null) {
                            p.check();
                            meta.put(pin+"_sha256",p.sha256());
                        }
                    }
                }
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See pca-project --help.");
            return 2;
        }
    }
}
