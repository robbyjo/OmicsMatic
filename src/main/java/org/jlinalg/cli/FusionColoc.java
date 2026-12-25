/* SPDX-License-Identifier: GPL-3.0-only */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.fusion.FusionColocalization;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Classical FUSION TWAS and COLOC for one or more aligned models. */
final class FusionColoc {
    private FusionColoc() {}

    private static final String HELP = """
        fusion-tools coloc --models FILE --coloc-p P --out NEW
          [--gwas-n N] [--panel-n FILE] [--max-impute 0.5] [--min-r2pred 0.7]
        Model TSV columns PANEL ID MODEL N variants ld. Optional N.tot. Without an N column
        provide --panel-n with PANEL N. Resolve input paths relative to the model list.
        Variant TSV columns SNP BP Z WEIGHT top1 [BETA SE]. Use aligned alleles and
        standardized prediction weights. Supply a matching LD matrix with SNP row labels.
        If either effect column is absent, provide --gwas-n. NA denotes missing data.
        Only full precision TWAS.P < P triggers classical COLOC. Check STATUS before PP4.
        SKIP3 restore missing files. FAIL2 fix input or option errors. Retry in a new directory.
        See docs/literature/fusion-coloc.md for preparing FUSION weights and reference inputs.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("models","coloc-p","out","gwas-n","panel-n","max-impute","min-r2pred"));
            return VariantScoreAnalysis.execute("fusion-tools","coloc",opts,out,err,
                    (dir,manifest,warnings) -> fit(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See fusion-tools coloc --help.");
            return 2;
        }
    }

    private static Object value(double d) { return Double.isFinite(d) ? d : "NA"; }

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> info,
                            List<String> warnings) throws IOException {
        double threshold = number(FollowupSupport.required(opts,"coloc-p"),"coloc-p");
        double max = number(opts.getOrDefault("max-impute","0.5"),"max-impute");
        double min = number(opts.getOrDefault("min-r2pred","0.7"),"min-r2pred");
        int gwasN = opts.containsKey("gwas-n") ? positive(opts.get("gwas-n"),"gwas-n") : 0;
        var input = new FusionColocInputs();
        var models = input.read(opts,warnings);
        var counts = new LinkedHashMap<String,Integer>();
        try (var results = output(dir,"results.tsv","PANEL","ID","MODEL","N","N.SOURCE","GWAS.INPUT",
                "NSNP","NWGT","MISSING.Z","MEAN.R2","TWAS.Z","TWAS.P","STATUS",
                "PP0","PP1","PP2","PP3","PP4","RAW.PP0","RAW.PP1","RAW.PP2","RAW.PP3","RAW.PP4");
             var snps = output(dir,"variants.tsv","PANEL","ID","SNP","BP","Z","Z.USED","R2","WEIGHT.USED",
                     "EQTL.Z","GWAS.Z.COLOC","SNP.PP.H4")) {
            for (var model : models) {
                var data = input.load(model,warnings);
                var r = FusionColocalization.analyze(data.variants(),data.ld(),model.name(),model.n(),
                        data.effects(),gwasN,threshold,max,min);
                var assoc = r.association();
                counts.merge(r.status(),1,Integer::sum);
                for (String w : r.warnings()) warnings.add(model.panel() + "/" + model.id() + " " + w);

                double[] weights = assoc.effectiveWeights();
                var row = new ArrayList<Object>(List.of(model.panel(),model.id(),model.name(),value(model.n()),
                        model.origin(),data.effects() ? "BETA_SE" : "Z_N",weights.length,
                        Arrays.stream(weights).filter(v -> v != 0).count(),assoc.missingZCount(),
                        value(assoc.meanR2AtNonzeroWeights()),assoc.complete() ? assoc.z() : "NA",
                        assoc.complete() ? assoc.pValue() : "NA",r.status()));
                if (r.coloc() == null) {
                    row.addAll(Collections.nCopies(10,"NA"));
                } else {
                    double[] pp = r.coloc().hypothesisPosteriors();
                    for (double p : pp) row.add(Math.rint(1000 * p) / 1000);
                    for (double p : pp) row.add(p);
                }
                results.printRecord(row.toArray());
                var byId = new HashMap<String,org.jlinalg.coloc.ColocAbfResult.Variant>();
                if (r.coloc() != null) for (var v : r.coloc().variants()) byId.put(v.id(),v);
                double[] z = assoc.completedZ(), r2 = assoc.imputationR2();
                for (int i = 0; i < weights.length; i++) {
                    var v = data.variants().get(i);
                    var abf = byId.get(v.id());
                    snps.printRecord(model.panel(),model.id(),v.id(),v.position(),value(v.z()),
                            assoc.complete() ? value(z[i]) : "NA",assoc.complete() ? value(r2[i]) : "NA",weights[i],
                            abf == null ? "NA" : abf.z1(),abf == null ? "NA" : abf.z2(),
                            abf == null ? "NA" : abf.sourceConditionalSharedPosterior());
                }
            }
        }
        input.finish(info);
        info.put("fusion_revision","9346c1222bffbb34499fa7a8e23c1b701b55cb05");
        info.put("coloc_method","coloc 5.2.3 ABF with both traits quantitative and sdY 1");
        info.put("models",models.size());
        info.put("status_counts",counts);
        info.put("coloc_p",threshold);
        info.put("max_impute",max);
        info.put("min_r2pred",min);
        if (gwasN > 0) info.put("gwas_n",gwasN);
        if (counts.containsKey("ABOVE_THRESHOLD")) warnings.add(counts.get("ABOVE_THRESHOLD")
                + " models did not pass the strict TWAS.P < --coloc-p test. Their posteriors are unavailable.");
    }
}
