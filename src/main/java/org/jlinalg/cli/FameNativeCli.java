/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Set;

public final class FameNativeCli {
    private FameNativeCli() {}

    public static final String HELP = """
        fame fit --bfile PLINK_PREFIX --phenotypes FILE --sample-key fid-iid|fid --variant BIM_ID
          --annotation FILE --gxg-bin ZERO_BASED --out NEW [--trait NAME] [--trace-vectors TSV]
          [--covariates FILE --fixed-focal true|false]
        Headerless annotation rows follow BIM order and each select one additive bin with a 1.
        FAME estimates one additive component per bin, one focal interaction component and residual noise.
        The phenotype, covariate and probe tables begin with FID IID. Use a complete genotype panel.
        Exact trace expectations are the default. Supply FAM-aligned Gaussian draws to match a specific original fit.
        Outputs: components.tsv (signed VC and analytic SE), diagnostics.tsv, manifest and WARNINGS.md.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return args.length == 0 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("bfile","phenotypes","sample-key","variant",
                    "annotation","gxg-bin","out","trait","trace-vectors","covariates","fixed-focal"));
            return VariantScoreAnalysis.execute("FAME","fit",options,out,err,(work, manifest, warnings) -> {
                Path prefix = Path.of(FollowupSupport.required(options,"bfile"));
                Path pheno = Path.of(FollowupSupport.required(options,"phenotypes"));
                String key = FollowupSupport.required(options,"sample-key");
                String id = FollowupSupport.required(options,"variant");
                String trait = options.get("trait");
                Path annotation = Path.of(FollowupSupport.required(options,"annotation"));
                var panel = SmeInputs.read(prefix,pheno,trait,key);
                if (panel.missingGenotypes() > 0)
                    throw new IllegalArgumentException(panel.missingGenotypes() + " missing BED genotype calls; the historical FAME program draws new genotypes during multiple passes. Use fit-original or supply a documented complete genotype panel");
                var bins = FameInputs.annotation(annotation, panel.variants().size());
                FollowupSupport.required(options,"gxg-bin");
                int gxg = FollowupSupport.integer(options,"gxg-bin",0,0,bins.width()-1);
                int focal = FameInputs.focal(panel.variants(),id);
                var variant = panel.variants().get(focal);
                double[] y = panel.y();
                boolean fixed = FollowupSupport.bool(options,"fixed-focal",false);
                if (options.containsKey("covariates")) {
                    Path cov = Path.of(options.get("covariates"));
                    y = FameInputs.adjust(cov,pheno,trait,key,panel,focal,fixed);
                    manifest.put("covariates_sha256", FollowupSupport.hash(cov));
                    warnings.add("FAME used supplied covariate columns without adding an intercept, then standardized the residual phenotype.");
                } else if (fixed) {
                    throw new IllegalArgumentException("--fixed-focal requires --covariates in this release");
                }
                double[][] z = null;
                if (options.containsKey("trace-vectors")) {
                    Path probes = Path.of(options.get("trace-vectors"));
                    z = SmeInputs.traces(probes,panel,key);
                    manifest.put("trace_vectors_sha256", FollowupSupport.hash(probes));
                } else {
                    warnings.add("Exact trace expectations were used. The original uses clock-seeded Gaussian projections. Supply --trace-vectors to reproduce a specific random draw.");
                }
                var model = new FameMoments(panel.x(),bins.bins(),bins.width(),gxg,focal,
                        FameInputs.focalMeanOverSd(prefix,id));
                var fit = model.fit(y,z);
                try (var table = VariantScoreAnalysis.output(work,"components.tsv",
                             "id","index","chromosome","position","component","vc","se");
                     var detail = VariantScoreAnalysis.output(work,"diagnostics.tsv",
                             "component","kernel_divisor","sampling_variance","status")) {
                    for (int c=0; c<fit.vc().length; c++) {
                        String name = c < bins.width() ? "additive_" + c : c == bins.width() ? "gxg" : "error";
                        String divisor = c < fit.sizes().length ? Integer.toString(fit.sizes()[c]) : "NA";
                        table.printRecord(id,variant.ordinal()+1,variant.chromosome(),variant.position(),name,
                                number(fit.vc()[c]), number(fit.se()[c]));
                        detail.printRecord(name,divisor,number(fit.samplingVariance()[c]),fit.status());
                    }
                }
                for (String ext : new String[]{"bed","bim","fam"})
                    manifest.put(ext + "_sha256",FollowupSupport.hash(Path.of(prefix + "." + ext)));
                manifest.put("annotation_sha256",FollowupSupport.hash(annotation));
                manifest.put("phenotypes_sha256",FollowupSupport.hash(pheno));
                manifest.put("input_samples",panel.samples().size());
                manifest.put("observed_phenotypes",y.length);
                manifest.put("background_variants",panel.variants().size());
                manifest.put("focal_bim_id",id);
                manifest.put("gxg_bin",gxg);
                manifest.put("fixed_focal",fixed);
                manifest.put("additive_bins",bins.width());
                manifest.put("trace_mode",z == null ? "exact" : "supplied_probes");
                manifest.put("supplied_probe_count",z == null ? 0 : z.length);
                manifest.put("status",fit.status());
                if (!fit.status().equals("OK"))
                    warnings.add(fit.status() + ". Check diagnostics.tsv for signed sampling variances. Inspect the annotation, probe count and sample size.");
                if (y.length < panel.samples().size())
                    warnings.add("Missing phenotypes were masked after genotype standardization on the complete FAM.");
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See fame fit --help.");
            return 2;
        }
    }

    private static String number(double value) {
        return Double.isFinite(value) ? Double.toString(value) : "NA";
    }
}
