/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MastConcordanceTest {
    @TempDir Path stage;
    private Map<String,String> inputs(String mast, String wilcoxon) throws IOException {
        Path m = stage.resolve("mast.tsv"), w = stage.resolve("wilcoxon.tsv");
        Files.writeString(m, "Geneid\tCelltype\tPTSD MAST log2FC\tPTSD MAST FDR\n" + mast);
        Files.writeString(w, "Geneid\tCelltype\tPTSD Wilcox log2FC\tPTSD Wilcox FDR\n" + wilcoxon);
        return new HashMap<>(Map.of("contrast","PTSD","mast",m.toString(),"wilcoxon",w.toString()));
    }
    @Test void joinsByCellAndGeneAndHonorsStrictIndependentCutoffs() throws Exception {
        var opts = inputs("g1\tAST\t0.5\t0.001\ng1\tEXN\t-1.2\t0.003\ng2\tEXN\t1\t0.001\n"
                        + "g3\tAST\t0.2630344058337938\t0.001\ng4\tEXN\t1\t0.01\n"
                        + "g5\tEXN\tNA\t0.001\ng6\tEXN\t1\t0.001\n",
                "g2\tEXN\t-1\t0.001\ng1\tEXN\t-2\t0.002\ng1\tAST\t0.9\t0.001\n"
                        + "g3\tAST\t0.9\t0.001\ng4\tEXN\t1\t0.002\ng5\tEXN\t1\t0.001\ng7\tEXN\t0.7\t0.005\n");
        var warnings = new ArrayList<String>();
        MastConcordance.run(opts,stage,new HashMap<>(),warnings);
        try (var t = PhmTables.open(stage.resolve("tests.tsv"),"mast_decision","wilcoxon_decision","concordance")) {
            var rows = t.getRecords();
            assertEquals(List.of("CONCORDANT_UP","CONCORDANT_DOWN","OPPOSITE_SIGNIFICANT","BELOW_THRESHOLD",
                    "BELOW_THRESHOLD","UNASSESSED","UNASSESSED","UNASSESSED"), rows.stream().map(r -> r.get("concordance")).toList());
            assertEquals("MISSING", rows.get(5).get("mast_decision"));
            assertEquals("ABSENT", rows.get(6).get("wilcoxon_decision"));
            assertEquals("ABSENT", rows.get(7).get("mast_decision"));
        }
        try (var t = PhmTables.open(stage.resolve("summary.tsv"),"scope","concordant_pairs","concordant_genes")) {
            var summary = t.getRecords().get(0);
            assertEquals("overall",summary.get("scope"));
            assertEquals("2",summary.get("concordant_pairs"));
            assertEquals("1",summary.get("concordant_genes"));
        }
        assertEquals(1,warnings.size());
    }
    @Test void duplicateAndInvalidStatisticsAreRejected() throws Exception {
        var opts = inputs("g\tEXN\t.5\t.003\ng\tEXN\t.6\t.002\n","g\tEXN\t1\t.003\n");
        assertTrue(assertThrows(IOException.class,() -> MastConcordance.run(opts,stage,new HashMap<>(),new ArrayList<>())).getMessage().contains("Duplicate"));
        var invalid = inputs("g\tEXN\t1\t1.01\n","g\tEXN\t.5\t.001\n");
        assertTrue(assertThrows(IOException.class,() -> MastConcordance.run(invalid,stage,new HashMap<>(),new ArrayList<>())).getMessage().contains("outside"));
    }
    @Test void retainedTypesAndExplicitColumnNamesApplyToBothMethods() throws Exception {
        Path m = stage.resolve("first"), w = stage.resolve("second");
        Files.writeString(m,"cell\tgene\teffect\tbh\nA\tX\t1\t.002\nB\tY\t-1\t.002\n");
        Files.writeString(w,"cell\tgene\teffect\tbonf\nA\tX\t2\t.002\nB\tY\t-2\t.002\n");
        var opts = Map.ofEntries(Map.entry("mast",m.toString()), Map.entry("wilcoxon",w.toString()),
                Map.entry("cell-type-column","cell"),Map.entry("gene-column","gene"),Map.entry("contrast","case vs control"),
                Map.entry("mast-effect","effect"),Map.entry("mast-adjusted-p","bh"),Map.entry("wilcoxon-effect","effect"),
                Map.entry("wilcoxon-adjusted-p","bonf"),Map.entry("cell-types","B"));
        MastConcordance.run(opts,stage,new HashMap<>(),new ArrayList<>());
        try (var t=PhmTables.open(stage.resolve("concordant.tsv"),"gene","cell_type")) {
            var rows=t.getRecords();
            assertEquals(1,rows.size());assertEquals("B",rows.get(0).get("cell_type"));
            assertEquals("Y",rows.get(0).get("gene"));
        }
    }
}
