/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** R035 Supplementary Methods, primary osteoarthritis tissues (Table 19 only). */
final class ColocOaTissues {
    private static final List<String> HEADER = List.of("Loci","Loci subgroup","LocusMin","LocusMax",
            "Phenotype","indep.gwas.snp","qtl","geneID","geneName1","genename2","N_credset",
            "lead.SNP","rsID","PP4","SNP.PP4","GWASLeadVarInCredset","NVarInCredset");
    private static final int FIRST = 4, LAST = 567;
    private final StringBuilder table = new StringBuilder("ROW\t").append(String.join("\t",HEADER))
            .append("\tSUGGESTIVE\tROBUST\tREASON\n");
    private final Map<String,Integer> reasons = new LinkedHashMap<>();
    private final Map<String,Integer> qtls = new LinkedHashMap<>();
    private final List<Integer> boundary = new ArrayList<>();
    private int next = FIRST-1, suggestive, robust;

    private ColocOaTissues() {}

    static void write(DeepRipeWorkbook book, Path dir, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        var tissue = new ColocOaTissues();
        book.rows("ST19",tissue::collect);
        if (tissue.next != LAST+1) throw new IOException("Incomplete ST19. Restore the original R035 workbook");
        Files.writeString(dir.resolve("tissues.tsv"),tissue.table,StandardOpenOption.CREATE_NEW);
        manifest.put("tissue_rows",LAST-FIRST+1);
        manifest.put("tissue_suggestive",tissue.suggestive);
        manifest.put("tissue_robust",tissue.robust);
        manifest.put("tissue_pp4_boundary_rows",tissue.boundary);
        manifest.put("tissue_reasons",tissue.reasons);
        manifest.put("tissue_qtl_counts",tissue.qtls);
        manifest.put("tissue_rule","ST19 only. Suggestive if PP4 > 0.8. Robust if also GWASLeadVarInCredset or NVarInCredset >= 1.");
        if (!tissue.boundary.isEmpty()) {
            warnings.add("WARNING. ST19 rows " + tissue.boundary + " report PP4 equal to 0.8. "
                    + "These rows do not pass the strict > 0.8 rule at reported precision. "
                    + "Check unrounded regional posteriors before interpreting the discrepancy.");
        }
        int below = LAST-FIRST+1-tissue.suggestive-tissue.boundary.size();
        if (below > 0) warnings.add("WARNING. " + below + " ST19 rows report PP4 below 0.8. "
                + "Review the source values before using the reported associations.");
        if (tissue.robust < tissue.suggestive) warnings.add("WARNING. " + (tissue.suggestive-tissue.robust)
                + " suggestive ST19 rows lack overlap and the GWAS lead. Check the original 95% credible sets.");
    }

    private void collect(int row, List<String> cells) throws IOException {
        if (row < FIRST-1) return;
        if (row > LAST) {
            // The pinned table has a legend in A569 and trailing formatting.
            if (row == 569 && !cells.isEmpty() && cells.get(0).startsWith("Loci subgroup,")
                    && cells.stream().skip(1).allMatch(String::isEmpty)) return;
            if (cells.stream().allMatch(String::isEmpty)) return;
            throw new IOException("Unexpected data after ST19 row " + LAST);
        }
        if (row != next) throw new IOException("Expected ST19 row " + next + ", found " + row);
        next++;
        if (row == FIRST-1) {
            if (!HEADER.equals(cells)) throw new IOException("Expected original ST19 columns A through Q");
            return;
        }
        Decision d = assess(row,cells);
        if (d.suggestive()) suggestive++;
        if (d.robust()) robust++;
        if (d.boundary()) boundary.add(row);
        reasons.merge(d.reason(),1,Integer::sum);
        qtls.merge(cells.get(6),1,Integer::sum);
        table.append(row).append('\t').append(String.join("\t",cells)).append('\t')
                .append(d.suggestive() ? 1 : 0).append('\t').append(d.robust() ? 1 : 0)
                .append('\t').append(d.reason()).append('\n');
    }

    record Decision(boolean suggestive, boolean robust, boolean boundary, String reason) {}

    static Decision assess(int row, List<String> cells) throws IOException {
        if (cells.size() != HEADER.size()) throw new IOException("Expected ST19 columns A through Q at row " + row);
        for (int i=0; i<cells.size(); i++) {
            String value = cells.get(i);
            if ((i != 9 && value.isBlank()) || value.indexOf('\t') >= 0 || value.indexOf('\n') >= 0
                    || value.indexOf('\r') >= 0) throw invalid(row,i);
        }
        count(row,cells,0,1);
        count(row,cells,1,1);
        if (count(row,cells,2,1) > count(row,cells,3,1))
            throw new IOException("Reversed locus bounds. Check ST19!C"+row+" (LocusMin) and ST19!D"+row+" (LocusMax)");
        int size = count(row,cells,10,1);
        double pp4 = probability(row,cells,13);
        probability(row,cells,14); // SNP.PP4 is conditional on H4 and does not drive the regional decision.
        boolean lead = switch (cells.get(15)) {
            case "1" -> true;
            case "0" -> false;
            default -> throw invalid(row,15);
        };
        int overlap = count(row,cells,16,0);
        if (overlap > size) throw invalid(row,16);
        if (pp4 <= 0.8) return new Decision(false,false,pp4 == 0.8,"PP4_AT_OR_BELOW_0.8");
        if (lead) return new Decision(true,true,false,overlap > 0 ? "BOTH" : "LEAD_ONLY");
        if (overlap > 0) return new Decision(true,true,false,"OVERLAP_ONLY");
        return new Decision(true,false,false,"NO_OVERLAP");
    }

    private static int count(int row, List<String> cells, int col, int minimum) throws IOException {
        String token = cells.get(col);
        try {
            int value = Integer.parseInt(token);
            if (value >= minimum && Integer.toString(value).equals(token)) return value;
        } catch (NumberFormatException ignored) { }
        throw invalid(row,col);
    }

    private static double probability(int row, List<String> cells, int col) throws IOException {
        try {
            BigDecimal numeric = new BigDecimal(cells.get(col));
            // Compare at Excel's double precision but keep the original XML token in the export.
            double value = numeric.doubleValue();
            if (numeric.signum() >= 0 && numeric.compareTo(BigDecimal.ONE) <= 0
                    && (numeric.signum() == 0 || value > 0)) return value;
        } catch (NumberFormatException ignored) { }
        throw invalid(row,col);
    }

    private static IOException invalid(int row, int col) {
        return new IOException("Check ST19!" + (char)('A'+col) + row + " (" + HEADER.get(col)
                + "). Restore the original workbook");
    }
}
