/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

public final class SmeNativeCli {
    private SmeNativeCli() {}
    public static final String HELP = """
        sme fit --bfile PLINK_PREFIX --phenotypes FILE --sample-key fid-iid|fid --out NEW
          [--trait NAME] [--variants IDS.txt] [--mask HDF5 --gxg-group gxg --ld-group ld]
          [--trace-vectors FILE]
        The phenotype table starts FID IID. Select a trait when it contains multiple traits.
        Probe files start FID IID and supply one finite column per complete trace vector.
        With no probe file, compute exact trace expectations. The original uses Gaussian random probes.
        Focal IDs are one per line. The additive background always includes all BIM variants.
        Outputs: results.tsv (GxG), components.tsv (GRM, GxG and error), diagnostics.tsv, and the run manifest.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return args.length == 0 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("bfile","phenotypes","sample-key","trait",
                    "variants","mask","gxg-group","ld-group","trace-vectors","out"));
            return VariantScoreAnalysis.execute("SME", "fit", options, out, err, (work, manifest, warnings) -> {
                Path prefix = Path.of(FollowupSupport.required(options,"bfile"));
                Path pheno = Path.of(FollowupSupport.required(options,"phenotypes"));
                String key = FollowupSupport.required(options,"sample-key");
                Path maskPath = options.containsKey("mask") ? Path.of(options.get("mask")) : null;
                if (maskPath == null && (options.containsKey("gxg-group") || options.containsKey("ld-group")))
                    throw new IllegalArgumentException("Group flags require an explicit HDF5 mask");
                var panel = SmeInputs.read(prefix, pheno, options.get("trait"), key);
                Path focalPath = options.containsKey("variants") ? Path.of(options.get("variants")) : null;
                var foci = SmeInputs.focalIds(focalPath, panel.variants());
                Path vectors = options.containsKey("trace-vectors") ? Path.of(options.get("trace-vectors")) : null;
                double[][] z = vectors == null ? null : SmeInputs.traces(vectors, panel, key);
                var model = new SmeMoments(panel.x(), panel.y(), z);
                var statuses = new TreeMap<String,Integer>();
                long ignored = 0;
                int reported = 0;
                try (var masks = new SmePartnerMask(maskPath, panel.x().length,
                             options.getOrDefault("gxg-group","gxg"), options.getOrDefault("ld-group","ld"));
                     var table = VariantScoreAnalysis.output(work,"results.tsv","id","index","chromosome","position",
                             "p","pve","vc","se");
                     var components = VariantScoreAnalysis.output(work,"components.tsv","id","component","vc","se","pve","p");
                     var diag = VariantScoreAnalysis.output(work,"diagnostics.tsv","id","status","active_partners",
                             "interaction_divisor","ignored_mask_indices","grm_sampling_variance",
                             "gxg_sampling_variance","error_sampling_variance")) {
                    String[] names = {"grm","gxg","error"};
                    for (int index : foci) {
                        var variant = panel.variants().get(index);
                        var choice = masks.select(index);
                        ignored += choice.ignoredOutOfRange();
                        var fit = model.fit(index, choice);
                        if (Double.isFinite(fit.p()[1])) reported++;
                        statuses.merge(fit.status(), 1, Integer::sum);
                        table.printRecord(variant.id(),index+1,variant.chromosome(),variant.position(),
                                val(fit.p()[1]),val(fit.pve()[1]),val(fit.vc()[1]),val(fit.se()[1]));
                        for (int j = 0; j < names.length; j++)
                            components.printRecord(variant.id(),names[j],val(fit.vc()[j]),val(fit.se()[j]),
                                    val(fit.pve()[j]),val(fit.p()[j]));
                        diag.printRecord(variant.id(),fit.status(),choice.partners().cardinality(),choice.divisor(),
                                choice.ignoredOutOfRange(),val(fit.samplingVariance()[0]),
                                val(fit.samplingVariance()[1]),val(fit.samplingVariance()[2]));
                    }
                }
                for (String ext : new String[]{"bed","bim","fam"})
                    manifest.put(ext + "_sha256", FollowupSupport.hash(Path.of(prefix + "." + ext)));
                manifest.put("phenotypes_sha256", FollowupSupport.hash(pheno));
                if (maskPath != null) manifest.put("mask_sha256", FollowupSupport.hash(maskPath));
                if (focalPath != null) manifest.put("focal_ids_sha256", FollowupSupport.hash(focalPath));
                if (vectors != null) manifest.put("trace_vectors_sha256", FollowupSupport.hash(vectors));
                manifest.put("samples", panel.samples().size());
                manifest.put("phenotypes_used", panel.y().length);
                manifest.put("observed_zero_phenotypes", panel.zeroPhenotypes());
                manifest.put("missing_genotypes_encoded_zero", panel.missingGenotypes());
                manifest.put("background_variants", panel.variants().size());
                manifest.put("focal_variants", foci.size());
                manifest.put("finite_interaction_p_values", reported);
                manifest.put("trace_method", z == null ? "exact trace expectation" : "supplied trace vectors");
                manifest.put("trace_vectors", z == null ? 0 : z.length);
                manifest.put("status_counts", statuses);
                if (z == null) warnings.add("Exact traces were used. To reproduce a particular original randomized fit, supply its trace vectors.");
                if (panel.missingGenotypes() > 0) warnings.add(panel.missingGenotypes() + " missing BED calls were encoded as zero allele-2 copies, following SME 0.0.1.");
                if (panel.y().length < panel.samples().size()) warnings.add("Phenotype NA/-9 rows were masked; allele frequencies were computed across the complete FAM.");
                if (panel.zeroPhenotypes() > 0) warnings.add("Observed zero phenotypes were counted and retained at zero during centering, following SME 0.0.1.");
                if (ignored > 0) warnings.add(ignored + " out-of-range mask indices were ignored. Verify that mask indices match BIM row order.");
                for (Map.Entry<String,Integer> entry : statuses.entrySet())
                    if (!entry.getKey().equals("OK")) warnings.add(entry.getKey() + " in " + entry.getValue() +
                            " focal row(s). Inspect diagnostics.tsv for partner counts and signed sampling variances.");
                if (reported == 0) warnings.add("No finite GxG P values. Check the phenotype, partner masks and estimability of the three moment components.");
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See sme fit --help.");
            return 2;
        }
    }

    private static String val(double v) {
        if (Double.isNaN(v)) return "NA";
        if (v == Double.POSITIVE_INFINITY) return "Inf";
        if (v == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(v);
    }
}
