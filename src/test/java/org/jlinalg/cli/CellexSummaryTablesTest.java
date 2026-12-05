/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class CellexSummaryTablesTest {
    @TempDir Path dir;
    private static final String HEADER = "gene_id\tA\t\"B\"\"type\"\n";
    private static final String ONE = "\"gene\"\"1\"";
    private static final String TWO = "gene 2";

    @Test void readsAllOriginalShapesAndPreservesQuotedAxesAndUnknownExclusionCounts() throws Exception {
        fixture();
        var result = CellexSummaryTables.compute(dir,false);
        assertEquals(List.of("gene\"1",TWO),result.genes());
        assertEquals(List.of("A","B\"type"),result.types());
        assertEquals(18,result.tables().size());
        assertEquals(-1,result.unexpressed());
        assertEquals(-1,result.anovaExcluded());
        assertEquals(2.0,result.tables().get("ges.esw")[0][0],1e-15);
    }

    @Test void rejectsReorderedAxesDuplicateIdentifiersAndIncompleteTables() throws Exception {
        fixture();
        write("mean_null",HEADER + TWO + "\t2\t2\n" + ONE + "\t2\t2\n");
        assertTrue(assertThrows(IOException.class,()->CellexSummaryTables.compute(dir,false)).getMessage().contains("order"));
        write("mean_null",HEADER + ONE + "\t2\t2\n" + ONE + "\t2\t2\n");
        assertThrows(IOException.class,()->CellexSummaryTables.compute(dir,false));
        write("mean_null",HEADER + ONE + "\t2\t2\n");
        assertThrows(IOException.class,()->CellexSummaryTables.compute(dir,false));
        write("mean_null","gene_id\tA\tA\n" + ONE + "\t2\t2\n" + TWO + "\t2\t2\n");
        assertThrows(IOException.class,()->CellexSummaryTables.compute(dir,false));
    }

    @Test void rejectsInvalidIntegerCountsAndOutOfOrderCellTypeSizes() throws Exception {
        fixture();
        for (String invalid : List.of("2.00000000000000000000001","-1","NaN","Inf","2147483648")) {
            write("n_nonzero",HEADER + ONE + "\t" + invalid + "\t2\n" + TWO + "\t2\t2\n");
            assertThrows(IOException.class,()->CellexSummaryTables.compute(dir,false),invalid);
        }
        write("n_nonzero",HEADER + ONE + "\t2\t2\n" + TWO + "\t2\t2\n");
        write("n_cells_per_anno_null","cell_type\tcount\n\"B\"\"type\"\t2\nA\t2\n");
        assertTrue(assertThrows(IOException.class,()->CellexSummaryTables.compute(dir,false)).getMessage().contains("order"));
    }

    private void fixture() throws IOException {
        for (String suffix : List.of("","_null")) {
            write("n_cells_per_anno"+suffix,"cell_type\tcount\nA\t2\n\"B\"\"type\"\t2e0\n");
            write("mean"+suffix,HEADER + ONE + "\t4\t2\n" + TWO + "\t3\t3\n");
            write("variance"+suffix,HEADER + ONE + "\t0.5\t1\n" + TWO + "\t2\t2\n");
            write("n_nonzero"+suffix,HEADER + ONE + "\t2\t2\n" + TWO + "\t2\t2\n");
        }
        write("overall_nonzero","gene_id\tnonzero\n" + ONE + "\t4\n" + TWO + "\t4\n");
        write("overall_mean","gene_id\tmean\n" + ONE + "\t3\n" + TWO + "\t3\n");
    }

    private void write(String key,String contents) throws IOException {
        try (var stream = new GZIPOutputStream(Files.newOutputStream(dir.resolve(key+".tsv.gz")))) {
            stream.write(contents.getBytes(StandardCharsets.UTF_8));
        }
    }
}
