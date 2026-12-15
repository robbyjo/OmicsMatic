/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** P213's per-gene Bonferroni selection followed by cell-type-specific local FDR. */
final class QvalueGeneInteractions {
    static final Set<String> OPTIONS = Set.of("input","out","group-column","gene-column","id-column","p-column",
            "exclude-groups","cutoff","pi0","lambda","pi0-method","smooth-df","smooth-log","transf","adj","eps",
            "trunc","monotone","density-coordinates");
    static final String HELP = """
            qvalue gene-interactions --input TSV[.gz] --group-column CELL --gene-column GENE --p-column P --out NEW
              Within each group, Bonferroni-adjust the observed interaction P values per gene, take the first
              minimum, then estimate q-values and local FDR across genes. selected.tsv uses local FDR < --cutoff
              (default 0.25). For P213, supply all model=interaction rows, including nonsignificant tests,
              and use --exclude-groups HSPC,Platelet. Optional --id-column preserves the marker ID. Density and pi0 options
              follow qvalue estimate. genes.tsv also reports the tail-area q-value for each selected gene test.
            """;

    private QvalueGeneInteractions() {}

    private record Test(long row, String id, double p) {}

    private static final class Gene {
        long count;
        final List<Test> recordLows = new ArrayList<>();

        void observe(Test test) {
            // A row that ties or exceeds an earlier raw P can never be the first adjusted minimum.
            if (recordLows.isEmpty() || test.p() < recordLows.get(recordLows.size() - 1).p()) {
                recordLows.add(test);
            }
            count++;
        }

        double adjusted(Test test) { return Math.min(1.0, count * test.p()); }
        double adjusted() { return adjusted(recordLows.get(recordLows.size() - 1)); }

        Test winner() {
            // Scaling in binary64 can tie distinct raw P values, even below the cap of one.
            double minimum = adjusted();
            int i = recordLows.size() - 1;
            while (i > 0 && adjusted(recordLows.get(i - 1)) == minimum) i--;
            return recordLows.get(i);
        }
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var input = PhmTables.input(options, "input");
        String group = FollowupSupport.required(options, "group-column");
        String gene = FollowupSupport.required(options, "gene-column");
        String p = FollowupSupport.required(options, "p-column");
        String id = options.get("id-column");
        double cutoff = PhmTables.number(options.getOrDefault("cutoff","0.25"), "cutoff");
        if (cutoff <= 0 || cutoff > 1) throw new IOException("Choose --cutoff in (0,1]");
        var excluded = new TreeSet<String>();
        if (options.containsKey("exclude-groups")) excluded.addAll(Arrays.asList(options.get("exclude-groups").split(",",-1)));
        if (excluded.contains("")) throw new IOException("Use comma-separated, nonempty group names for --exclude-groups");
        var families = new TreeMap<String,TreeMap<String,Gene>>();
        String[] required = id == null ? new String[]{group,gene,p} : new String[]{group,gene,p,id};
        long omitted = 0, excludedRows = 0;
        try (var table = PhmTables.open(input.path(), required)) {
            for (var row : table) {
                String familyName = PhmTables.field(row, group);
                String geneName = PhmTables.field(row, gene);
                if (excluded.contains(familyName)) {
                    excludedRows++;
                    continue;
                }
                String value = row.get(p).strip();
                if (value.isEmpty() || value.equals("NA") || value.equals("NaN")) {
                    omitted++;
                    continue;
                }
                double probability = PhmTables.number(value, p);
                if (probability < 0 || probability > 1) throw new IOException("Invalid P at row " + row.getRecordNumber());
                var genes = families.computeIfAbsent(familyName, unused -> new TreeMap<>());
                var tests = genes.computeIfAbsent(geneName, unused -> new Gene());
                tests.observe(new Test(row.getRecordNumber(), id == null ? "" : row.get(id), probability));
            }
        }
        if (families.isEmpty()) throw new IOException("Supply a full interaction family with observed P values");
        if (omitted > 0) warnings.add(omitted + " missing P values omitted before within-gene Bonferroni adjustment.");
        String[] header = {"group","gene","row","id","p","n_tests","bonferroni_p","qvalue","lfdr","selected"};
        try (var all = VariantScoreAnalysis.output(out, "genes.tsv", header);
             var discoveries = VariantScoreAnalysis.output(out, "selected.tsv", header);
             var summary = VariantScoreAnalysis.output(out, "families.tsv", "group","genes","pi0","selected")) {
            for (var entry : families.entrySet()) {
                var genes = entry.getValue();
                double[] values = genes.values().stream().mapToDouble(Gene::adjusted).toArray();
                QvalueNative.Estimates estimates;
                try {
                    estimates = QvalueNative.analyze(values, options, true, true);
                } catch (IOException ex) {
                    throw new IOException("Group " + entry.getKey() + ": " + ex.getMessage(), ex);
                }
                int index = 0, selected = 0;
                for (var item : genes.entrySet()) {
                    Gene bucket = item.getValue();
                    Test test = bucket.winner();
                    double lfdr = estimates.lfdr()[index];
                    boolean pass = lfdr < cutoff;
                    Object[] fields = {entry.getKey(),item.getKey(),test.row(),test.id(),test.p(),bucket.count,
                            values[index],estimates.qvalues()[index],lfdr,pass};
                    all.printRecord(fields);
                    if (pass) {
                        discoveries.printRecord(fields);
                        selected++;
                    }
                    index++;
                }
                summary.printRecord(entry.getKey(),genes.size(),estimates.pi0(),selected);
            }
        }
        input.check();
        manifest.put("input_sha256",input.sha256());
        manifest.put("independent_families",families.size());
        manifest.put("excluded_groups",new ArrayList<>(excluded));
        manifest.put("excluded_rows",excludedRows);
        manifest.put("missing_p_rows",omitted);
        manifest.put("local_fdr_cutoff",cutoff);
    }
}
