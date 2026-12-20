/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.ScdrsScores;
import static org.jlinalg.cli.MagmaAssociationInputs.*;

/** Model-specific sensitivity to the correction family. No model is fitted here. */
final class MagmaAssociationComparison {
    private MagmaAssociationComparison() {}
    static final String HELP = """
        magma-celltyping compare-associations (--tests TSV | --runs TSV) --magma TSV
          (--profile p035 | --design TSV --stage NAME --dataset NAME --region NAME)
          [--ewce TSV --published TSV] [--alpha 0.05] --out NEW
          Compare BH adjustment across all factors and the declared focal subset separately for each model.
          --magma is a table of published adjusted probabilities. See docs/literature/magma-celltyping/ASSOCIATIONS.md.
        """;
    static final Set<String> OPTIONS = Set.of("out","tests","runs","magma","profile","design","stage","dataset",
            "region","ewce","published","alpha");
    private static final String COLUMNS = FULL + "\tbh_all\tbh_focal\tpublished_factor\tpublished_magma_fdr\tewce_fdr"
            + "\tpublished_average\tmean_all\tmean_focal\tclass_all\tclass_focal\tmean_class_all\tmean_class_focal"
            + "\tcell_class";
    private static final List<String> LABELS =
            List.of("both_significant","published_only","reanalysis_only","both_nonsignificant");

    private static final class Tally {
        final int[] counts = new int[LABELS.size()];

        String compare(double published, double calculated, double alpha) {
            int index = (published < alpha ? 0 : 2) + (calculated < alpha ? 0 : 1);
            counts[index]++;
            return LABELS.get(index);
        }

        void write(BufferedWriter out, String mode, String family, String metric, int size, double alpha) throws IOException {
            out.write(String.join("\t", mode, family, metric, Integer.toString(size), Integer.toString(Arrays.stream(counts).sum())));
            for (int count : counts) out.write("\t" + count);
            out.write("\t" + alpha + "\n");
        }
    }

    private static void audit(String value, double expected, String name, Key key) throws IOException {
        if (Double.isNaN(expected)) {
            if ("NA".equals(value)) return;
        } else if (Math.abs(probability(value,name) - expected) <= 1e-12 * expected) return;
        throw new IOException("Cached " + name + " differs from the recalculated or published value for " + key);
    }

    private static String num(double x) {
        return Double.isNaN(x) ? "NA" : Double.toString(x);
    }

    static Map<String,Object> run(Map<String,String> opts, Path out, Map<String,String> hashes,
                                  List<String> warnings) throws IOException {
        var data = new MagmaAssociationInputs(opts,hashes);
        int rows = 0, changed = 0, checked = 0, differences = 0, negative = 0;
        try (var tests = Files.newBufferedWriter(out.resolve("associations.tsv"));
             var summary = Files.newBufferedWriter(out.resolve("summary.tsv"))) {
            tests.write(COLUMNS + "\n");
            summary.write("mode\tfamily\tmetric\tfamily_size\tcompared\t" + String.join("\t",LABELS) + "\talpha\n");
            for (var model : data.models.entrySet()) {
                String mode = model.getKey();
                var group = model.getValue().values();
                double[] all = ScdrsScores.benjaminiHochberg(group.stream().mapToDouble(Test::p).toArray());
                double[] focal = ScdrsScores.benjaminiHochberg(group.stream()
                        .filter(t -> !data.factors.get(t.key().factor()).equals("NA")).mapToDouble(Test::p).toArray());
                var allMagma = new Tally();
                var focalMagma = new Tally();
                var allMean = new Tally();
                var focalMean = new Tally();
                int i = 0, j = 0;
                for (var t : group) {
                    var key = t.key();
                    String[] f = t.fields();
                    String label = data.factors.get(key.factor());
                    boolean shown = !label.equals("NA");
                    var publishedKey = new Key(label,key.cell());
                    double a = all[i++], b = shown ? focal[j++] : Double.NaN;
                    double reported = shown ? data.magma.get(publishedKey).value() : Double.NaN;
                    if (f.length == 12) {
                        audit(f[9],a,"all-factor BH",key);
                        audit(f[10],b,"focal BH",key);
                        audit(f[11],reported,"MAGMA FDR",key);
                        checked++;
                    }
                    String classA = "NA", classB = "NA", meanClassA = "NA", meanClassB = "NA", cellClass = "NA";
                    double ewce = Double.NaN, published = Double.NaN, meanA = Double.NaN, meanB = Double.NaN;
                    if (shown) {
                        cellClass = data.magma.get(publishedKey).cellClass();
                        classA = allMagma.compare(reported,a,data.alpha);
                        classB = focalMagma.compare(reported,b,data.alpha);
                        if (!classA.equals(classB)) changed++;
                        if ((reported < data.alpha) != (a < data.alpha) || (reported < data.alpha) != (b < data.alpha)) differences++;
                        if (data.withMeans) {
                            ewce = data.ewce.get(publishedKey).value();
                            published = data.published.get(publishedKey).value();
                            // Keep the reported average independent of the rounded component columns.
                            meanA = (ewce + a) / 2;
                            meanB = (ewce + b) / 2;
                            meanClassA = allMean.compare(published,meanA,data.alpha);
                            meanClassB = focalMean.compare(published,meanB,data.alpha);
                        }
                    }
                    if (f.length > 5 && Double.parseDouble(f[5]) < 0 && (a < data.alpha || b < data.alpha)) negative++;
                    if (f.length == 5) tests.write(String.join("\t",f[0],f[1],f[2],f[3],"NA","NA","NA","NA",f[4]));
                    else tests.write(String.join("\t",Arrays.copyOf(f,9)));
                    tests.write("\t" + String.join("\t",num(a),num(b),label,num(reported),num(ewce),num(published),
                            num(meanA),num(meanB),classA,classB,meanClassA,meanClassB,cellClass) + "\n");
                    rows++;
                }
                allMagma.write(summary,mode,"all","magma",all.length,data.alpha);
                focalMagma.write(summary,mode,"focal","magma",focal.length,data.alpha);
                if (data.withMeans) {
                    allMean.write(summary,mode,"all","mean",all.length,data.alpha);
                    focalMean.write(summary,mode,"focal","mean",focal.length,data.alpha);
                }
            }
        }
        if (differences > 0)
            warnings.add(differences + (differences == 1 ? " focal MAGMA row disagrees" : " focal MAGMA rows disagree")
                    + " with the publication in at least one family. "
                    + "Check the discordant rows in associations.tsv before interpreting them.");
        if (negative > 0)
            warnings.add(negative + (negative == 1 ? " row below the cutoff has" : " rows below the cutoff have")
                    + " negative beta. Check the test direction before reporting positive enrichment.");
        warnings.add("Sensitivity analysis only. Confirm complete model inputs, factor mapping, cell labels and directions. "
                + "BH runs separately for each mode, first on all factors and independently on the focal subset. "
                + "Significance uses a strict cutoff of " + data.alpha + ". No new model was fitted.");
        if (opts.containsKey("runs"))
            warnings.add("Check test directions against the original MAGMA logs. The run manifest supplies these labels.");
        if (data.study) warnings.add("P035. The authors' original expression matrices and exact correction families are unavailable. "
                + "These comparisons cover adult Siletti non-neuronal cells only. Keep the model results separate.");
        if (data.withMeans) warnings.add("The mean reuses the published adjusted EWCE value. It is a descriptive comparison. "
                + "Do not interpret this average as a newly calibrated FDR.");
        var detail = new LinkedHashMap<String,Object>();
        detail.put("profile",data.study ? "p035" : "custom");
        detail.put("stage",data.stage);
        detail.put("dataset",data.dataset);
        detail.put("region",data.region);
        detail.put("factor_mapping",data.factors);
        detail.put("directions",data.directions);
        detail.put("alpha",data.alpha);
        detail.put("rows",rows);
        detail.put("cached_rows_checked",checked);
        detail.put("focal_rows_per_mode",data.magma.size());
        detail.put("magma_decisions_changed_by_family",changed);
        detail.put("magma_rows_disagreeing_with_report",differences);
        detail.put("negative_beta_below_cutoff",negative);
        return detail;
    }
}
