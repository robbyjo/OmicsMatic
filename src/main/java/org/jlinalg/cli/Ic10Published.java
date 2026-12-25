/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** A cross-tabulation of published CUBRICS subtype calls, with no model fitting. */
final class Ic10Published {
    private Ic10Published() {}

    private static final String SHA256 = "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888";
    private static final List<String> RECRUITMENT = List.of("ALL", "P", "R");
    private static final List<String> PAM50 = List.of("LumA", "LumB", "Her2", "Basal", "Normal", "NA");
    private static final List<String> INTCLUST = List.of("1","2","3","4","5","6","7","8","9","10","NA");

    static void run(Path file, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var pin = AnalysisFileSupport.Pin.read(file);
        if (!SHA256.equals(pin.sha256()))
            throw new IOException("SHA-256 mismatch. Restore the original P042 workbook 41586_2025_9812_MOESM3_ESM.xlsx");
        var counts = new Counts();
        try (var book = new DeepRipeWorkbook(file)) {
            book.rows("ST12", counts);
        }
        pin.check();
        counts.write(dir);
        manifest.put("study", "P042, DOI 10.1038/s41586-025-09812-3, CUBRICS Supplementary Table 12");
        manifest.put("published_workbook_sha256", pin.sha256());
        manifest.put("published_samples", counts.total[0]);
        manifest.put("published_missing_pairs", counts.missing[0]);
        warnings.add("P042. These are published assignments only. Check the original inputs and model settings "
                + "before attempting replication. Keep the " + counts.missing[0]
                + " paired NA rows in the cohort total and exclude them from subtype comparisons.");
    }

    static final class Counts implements DeepRipeWorkbook.Rows {
        private final int[][][] cells = new int[RECRUITMENT.size()][PAM50.size()][INTCLUST.size()];
        private final int[] total = new int[RECRUITMENT.size()];
        private final int[] missing = new int[RECRUITMENT.size()];
        private boolean header;

        @Override public void accept(int row, List<String> fields) throws IOException {
            // Row 1 is the title. The first footnote is at row 1370.
            if (row < 4 || row > 1368) return;
            if (fields.size() < 17) throw new IOException("Incomplete ST12 row " + row);
            String id = fields.get(0), group = fields.get(1), pam = fields.get(15), ic = fields.get(16);
            if (row == 4) {
                if (header || !id.equals("ID") || !group.equals("Recruitment")
                        || !pam.equals("PAM50") || !ic.equals("IntClust"))
                    throw new IOException("Check ST12 headers in columns A, B, P and Q");
                header = true;
                return;
            }
            if (!header || row != total[0] + 5 || !id.equals(Integer.toString(row - 4)))
                throw new IOException("Check ST12 row order and identifier at row " + row);
            int g = RECRUITMENT.indexOf(group), p = PAM50.indexOf(pam), i = INTCLUST.indexOf(ic);
            if (g <= 0 || p < 0 || i < 0)
                throw new IOException("Unexpected ST12 recruitment or subtype at row " + row);
            if (pam.equals("NA") != ic.equals("NA"))
                throw new IOException("Unpaired missing ST12 subtypes at row " + row);
            count(0, p, i);
            count(g, p, i);
        }

        private void count(int group, int pam, int ic) {
            cells[group][pam][ic]++;
            total[group]++;
            if (INTCLUST.get(ic).equals("NA")) missing[group]++;
        }

        void write(Path dir) throws IOException {
            if (total[1] != 904 || total[2] != 460 || missing[1] != 94 || missing[2] != 61)
                throw new IOException("Check P042 ST12 recruitment totals and paired missing calls");
            try (var table = output(dir, "published-counts.tsv", "recruitment", "pam50", "intclust", "n");
                 var summary = output(dir, "published-summary.tsv", "recruitment", "total", "paired", "missing")) {
                for (int g = 0; g < RECRUITMENT.size(); g++) {
                    String name = RECRUITMENT.get(g);
                    summary.printRecord(name, total[g], total[g] - missing[g], missing[g]);
                    for (int p = 0; p < PAM50.size(); p++)
                        for (int i = 0; i < INTCLUST.size(); i++)
                            table.printRecord(name, PAM50.get(p), INTCLUST.get(i), cells[g][p][i]);
                }
            }
        }
    }
}
