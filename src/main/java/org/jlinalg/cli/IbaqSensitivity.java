/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Compare variance and missing-value assumptions on the same filtered iBAQ rows. */
final class IbaqSensitivity {
    private IbaqSensitivity() {}

    private static final String WORKBOOK = "cde68e462fdc9e2ee81917f55320f1c15d2c6411df3501d28ead1bfae1f38d65";
    private static final List<String> MODELS = List.of("filled_pooled","filled_welch","observed_pooled","observed_welch");

    static void extract(Pin book, Path dest, Map<String,Object> m, List<String> warnings) throws IOException {
        if (!WORKBOOK.equals(book.sha256()))
            throw new IOException("Restore the unmodified P230 mmc2.xlsx from PMC11339613. "
                    + "For independent intensity tables use protein-groups ibaq --reference GROUP");
        m.put("workbook_sha256", book.sha256());
        m.put("worksheet", "Table S3");
        m.put("vendor_search", "SKIPPED");
        var samples = new ArrayList<String>();
        samples.add("Protein IDs");
        int[] next = {1};
        try (var design = output(dest,"design.tsv","sample","group");
             var workbook = new DeepRipeWorkbook(book.path())) {
            for (String group : List.of("WT","A110T","L266S","G267S","R359C")) {
                for (int i=1; i<=3; i++) {
                    samples.add(group+"_"+i);
                    design.printRecord(group+"_"+i,group);
                }
            }
            try (var table = output(dest,"p230.tsv",samples.toArray(String[]::new))) {
                workbook.rows("Table S3",(row,cells) -> {
                    if (row != next[0]++ || cells.isEmpty() || cells.size()>19)
                        throw new IOException("Check P230 workbook row "+row);
                    if (row==1) {
                        if (!cells.get(0).startsWith("Table S4.")) throw new IOException("Expected Table S4 caption");
                    } else if (row==2) {
                        if (!cells.get(0).equals("Protein IDs") || cells.size()!=19
                                || !cells.subList(4,19).equals(samples.subList(1,16)))
                            throw new IOException("Check P230 sample order in E2:S2");
                    } else {
                        Object[] record = new Object[16];
                        record[0] = cells.get(0);
                        for (int i=1; i<record.length; i++) record[i] = i+3<cells.size() ? cells.get(i+3) : "";
                        table.printRecord(record);
                    }
                });
            }
        }
        book.check();
        if (next[0]!=475) throw new IOException("Expected P230 workbook rows 3 through 474");
        warnings.add("P230. Table S4 is on the worksheet named Table S3. The licensed MaxQuant search was skipped. "
                + "This comparison starts from published iBAQ values. The paper does not specify a variance model.");
    }

    static BitSet observed(double[] values) {
        var mask = new BitSet(values.length);
        for (int i=0; i<values.length; i++) if (Double.isFinite(values[i])) mask.set(i);
        return mask;
    }

    private static int[] observed(int[] group, BitSet mask) {
        return Arrays.stream(group).filter(mask::get).toArray();
    }

    static Map<String,int[]> indices(Map<String,List<Integer>> groups, String reference) throws IOException {
        if (!groups.containsKey(reference) || groups.size()<2)
            throw new IOException("Choose --reference from a design with at least two groups");
        Map<String,int[]> indices = new LinkedHashMap<>();
        for (var entry : groups.entrySet()) {
            if (entry.getValue().size()<2) throw new IOException("Supply replicates for group "+entry.getKey());
            indices.put(entry.getKey(),entry.getValue().stream().mapToInt(Integer::intValue).toArray());
        }
        return indices;
    }

    static void compare(Path dir, String reference, Map<String,List<Integer>> groups,
                        List<ProteinGroupsCli.Protein> proteins, List<BitSet> observed,
                        Map<String,Object> manifest, List<String> warnings) throws IOException {
        var indices = indices(groups,reference);
        int[] ref = indices.remove(reference);
        var header = new ArrayList<>(List.of("protein_id","group","reference","observed_group","observed_reference"));
        for (String model : MODELS)
            for (String field : List.of("difference","se","df","t","p","pass")) header.add(model+"_"+field);
        header.addAll(List.of("variance_changed","pooled_changed","welch_changed"));
        long[] passes = new long[MODELS.size()];
        long total=0, variance=0, pooled=0, welch=0, zero=0;
        try (var table = output(dir,"contrasts.tsv",header.toArray(String[]::new))) {
            for (var group : indices.entrySet()) {
                int[] sample = group.getValue();
                for (int i=0; i<proteins.size(); i++) {
                    var protein = proteins.get(i);
                    double[] x = protein.values();
                    int[] a = observed(sample,observed.get(i)), b = observed(ref,observed.get(i));
                    var row = new ArrayList<Object>(header.size());
                    Collections.addAll(row,protein.id(),group.getKey(),reference,a.length,b.length);
                    boolean[] pass = new boolean[MODELS.size()];
                    boolean degenerate = false;
                    for (int k=0; k<pass.length; k++) {
                        var t = PerseusStatistics.ibaqTwo(x,k<2 ? sample : a,k<2 ? ref : b,k%2==1);
                        pass[k] = PerseusCli.ibaqPass(t);
                        if (pass[k]) passes[k]++;
                        if (t.se()==0) degenerate = true;
                        Collections.addAll(row,t.difference(),t.se(),t.df(),t.statistic(),t.p(),pass[k]);
                    }
                    boolean v = pass[0]!=pass[1], p = pass[0]!=pass[2], w = pass[1]!=pass[3];
                    Collections.addAll(row,v,p,w);
                    table.printRecord(row.toArray());
                    total++;
                    if (v) variance++;
                    if (p) pooled++;
                    if (w) welch++;
                    if (degenerate) zero++;
                }
            }
        }
        manifest.put("reference",reference);
        manifest.put("contrasts",total);
        manifest.put("minimum_fold_magnitude",1.5);
        manifest.put("p_strict_upper_bound",0.05);
        for (int k=0; k<passes.length; k++) manifest.put(MODELS.get(k)+"_pass",passes[k]);
        manifest.put("variance_changed",variance);
        manifest.put("pooled_changed",pooled);
        manifest.put("welch_changed",welch);
        manifest.put("zero_se_contrasts",zero);
        warnings.add("Review contrasts.tsv before interpreting nominal two-sided tests. Of "+total+" comparisons, "
                + variance+" change with the variance model after imputation. Comparing filled and observed data, "
                + pooled+" change under pooled tests and "+welch+" under Welch tests. "
                + "These counts may overlap. No multiple-testing correction was applied.");
        if (zero>0) warnings.add("Check "+zero+" comparisons with zero standard error. Affected tests use t=0 and P=1.");
    }
}
