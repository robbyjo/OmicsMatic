/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class UkbnmrExtractTest {
    @TempDir Path tmp;
    private List<String> invoke(String op, String tsv, List<String> warnings) throws Exception {
        Path in=tmp.resolve("input.tsv"), out=Files.createTempDirectory(tmp,"results");
        Files.writeString(in,tsv);
        UkbnmrExtract.run(op,Map.of("input",in.toString()),out,new HashMap<>(),warnings);
        return Files.readAllLines(out.resolve(op.equals("prepare-rap") ? "raw.tsv" : "biomarkers.tsv"));
    }
    @Test void projectionsOrderNumericIdsAndFillVisitSpecificColumns() throws Exception {
        String tsv="eid\t23401-1.0\t23400-0.0\t23401-0.0\n10\t3\t\t\n2\tNA\t1\t2\n20\tNA\tNA\tNA\n";
        assertEquals(List.of("eid\tvisit_index\tnon_HDL_C\tTotal_C","2\t0\t2\t1","10\t1\t3\tNA"),
                invoke("extract-biomarkers",tsv,new ArrayList<>()));
    }
    @Test void processesTextIdsAndPreservesRepeatRows() throws Exception {
        String s="eid\tcholesterol_f23400_0_0\tcholesterol_f23400_0_1\nz\t5\t1\na\t3\t2\n";
        assertEquals(List.of("eid\tvisit_index\tTotal_C","a\t0\t3","a\t0\t2","z\t0\t5","z\t0\t1"),
                invoke("extract-biomarkers",s,new ArrayList<>()));
    }
    @Test void processedInputKeepsMetadataAndOrder() throws Exception {
        assertEquals(List.of("guide\tTotal_C","x\t2","y\tNA"),invoke("extract-biomarkers",
                "guide\tTotal_C\nx\t2\ny\tNA\n",new ArrayList<>()));
    }
    @Test void rapUsesPublishedSubstitutionAndReportsArraySuffix() throws Exception {
        var warnings=new ArrayList<String>();
        assertEquals(List.of("eid\tf.23400.0.0\tf.23700.0.0_a1","3\t1\t4"),
                invoke("prepare-rap","eid\tp23400_i0\tp23700_i0_a1\n3\t1\t4\n",warnings));
        assertFalse(warnings.isEmpty());
        assertThrows(IOException.class,()->invoke("prepare-rap","eid\tp23400_i0\tf.23400.0.0\n1\t1\t1\n",warnings));
    }
    @Test void recognizesDocumentedShiftAndRejectsUnknownHeaders() throws Exception {
        var warnings=new ArrayList<String>();
        assertEquals(List.of("eid\tvisit_index\tTotal_C","8\t0\t2.7"),invoke("extract-biomarkers",
                "eid\t23400-0.0\t999-0.0\nNA\t8\t2.7\n",warnings));
        assertFalse(warnings.isEmpty());
        assertThrows(IOException.class,()->invoke("extract-biomarkers","eid\tp23400_i0\n1\t2\n",warnings));
    }
    @Test void diskSortRetainsEveryRow() throws Exception {
        var input=new StringBuilder("eid\tf.23400.0.0\n");
        for(int n=4210;n>0;n--) input.append(n).append("\t1.2\n");
        var rows=invoke("extract-biomarkers",input.toString(),new ArrayList<>());
        assertEquals(4211,rows.size());
        assertEquals("1\t0\t1.2",rows.get(1));
        assertEquals("4210\t0\t1.2",rows.get(4210));
    }
}
