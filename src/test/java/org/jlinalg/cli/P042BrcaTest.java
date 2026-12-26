/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class P042BrcaTest {
    @TempDir Path dir;
    private static final List<String> ST2 = List.of("ID","CHROM","POS","REF","ALT","SYMBOL",
            "HGVSc","HGVSp","Consequence","Clinvar","HRD score");

    private static List<String> clinical(String id, String pam, String ic) {
        var x = new ArrayList<>(Collections.nCopies(17,""));
        x.set(0,id);
        x.set(15,pam);
        x.set(16,ic);
        return x;
    }

    private static List<String> variant(String id, String pos, String clinvar, String score) {
        return List.of(id,"chr13",pos,"A","AC","BRCA2","c.example","","Frameshift variant",clinvar,score);
    }

    private static List<String> replace(List<String> original, int column, String value) {
        var row = new ArrayList<>(original);
        row.set(column,value);
        return row;
    }

    private static P042Brca.Audit fixture() throws IOException {
        var a = new P042Brca.Audit();
        a.clinical(1,List.of("Title"));
        a.clinical(4,clinical("ID","PAM50","IntClust"));
        // Deliberately change clinical row order to exercise the ID join.
        a.clinical(5,clinical("2","NA","NA"));
        a.clinical(6,clinical("1","Basal","10"));
        a.clinical(1370,List.of("Footnote"));
        a.variants(1,List.of("Title"));
        a.variants(3,ST2);
        return a;
    }

    @Test void countsRowsIdsAndExactAllelesSeparatelyAndKeepsUnreportedLabels() throws Exception {
        var a = fixture();
        a.variants(4,variant("1","12","","0.3"));
        a.variants(5,variant("2","12","","0.40"));
        a.variants(6,replace(variant("1","12","Unknown","0.30"),4,"AG"));
        a.variants(7,variant("2","13","NA","0.4"));
        a.write(dir);
        var rows = Files.readAllLines(dir.resolve("rows.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).endsWith("\tc.example\t\tFrameshift variant\t\t0.3\tBasal\t10"));
        assertTrue(rows.get(2).endsWith("\tNA\tNA"));
        var summary = Files.readAllLines(dir.resolve("summary.tsv"));
        assertEquals("field\tvalue\trows\tids\talleles",summary.get(0));
        assertEquals("all\tall\t4\t2\t3",summary.get(1));
        assertEquals("gene\tBRCA2\t4\t2\t3",summary.get(2));
        assertTrue(summary.containsAll(List.of("clinvar\t\t2\t2\t1","clinvar\tUnknown\t1\t1\t1",
                "clinvar\tNA\t1\t1\t1","pam50\tNA\t2\t1\t2","intclust\t10\t2\t1\t2")));
        var cross = Files.readAllLines(dir.resolve("cross.tsv"));
        assertTrue(cross.containsAll(List.of("pam50\tBasal\tintclust\t10\t2\t1\t2",
                "clinvar\t\tpam50\tNA\t1\t1\t1","gene\tBRCA2\tclinvar\t\t2\t2\t1")));
        assertEquals(10,cross.stream().skip(1).map(x -> x.split("\t"))
                .map(x -> List.of(x[0],x[2])).distinct().count());
    }

    @Test void checksStrictThresholdWithDecimalPrecisionAndRejectsInvalidValues() throws Exception {
        var a = fixture();
        for (String value : List.of("-","NaN","Infinity","0","-0.1","1.00000000000000001","0.20","2E-1","0.19",""))
            assertThrows(IOException.class, () -> a.variants(4,variant("1","12","",value)));
        a.variants(4,variant("1","12","","0.20000000000000001"));
        a.variants(5,variant("2","12","","1"));
    }

    @Test void checksIdJoinRecurrenceAndAnnotationConsistency() throws Exception {
        var a = fixture();
        assertThrows(IOException.class, () -> a.variants(4,variant("3","12","","0.4")));
        a.variants(4,variant("1","12","","0.4"));
        assertThrows(IOException.class, () -> a.variants(5,variant("1","12","","0.4")));
        assertThrows(IOException.class, () -> a.variants(5,variant("1","13","","0.5")));
        assertThrows(IOException.class, () -> a.variants(5,variant("2","12","Unknown","0.4")));
        a.variants(5,variant("2","12","","0.5"));
        assertThrows(IOException.class,a::requireComplete);
    }

    @Test void rejectsMismatchedClinicalIdsSubtypesAndHeaders() throws Exception {
        var a = fixture();
        for (var fields : List.of(clinical("1","LumA","1"),clinical("03","LumA","1"),
                clinical("3","Basal","NA"),clinical("3","NA","10"),clinical("3","Her2","0"),
                clinical("3","HER2","2"),clinical("3","LumB","11")))
            assertThrows(IOException.class, () -> a.clinical(7,fields));
        assertThrows(IOException.class, () -> a.clinical(8,clinical("3","Basal","1")));
        var fresh = new P042Brca.Audit();
        assertThrows(IOException.class, () -> fresh.clinical(4,clinical("ID","IntClust","PAM50")));
        assertThrows(IOException.class, () -> fresh.clinical(5,clinical("1","LumA","1")));
        assertThrows(IOException.class, () -> fresh.variants(3,replace(ST2,9,"ClinVar")));
        assertThrows(IOException.class, () -> fresh.variants(4,variant("1","12","","0.4")));
        assertThrows(IOException.class, () -> fresh.write(dir));
        assertFalse(Files.exists(dir.resolve("rows.tsv")));
    }

    @Test void checksCoordinateAlleleGeneAndRowShape() throws Exception {
        var a = fixture();
        var r = variant("1","12","","0.4");
        for (var bad : List.of(replace(r,0,""),replace(r,1,"chr17"),replace(r,2,"0"),replace(r,2,"12.0"),
                replace(r,3,"N"),replace(r,4,"A"),replace(r,5,"BRCA1"),replace(r,6,""),
                replace(r,8,"bad\tlabel"),replace(r,9," Unknown"),r.subList(0,10)))
            assertThrows(IOException.class, () -> a.variants(4,bad));
        assertThrows(IOException.class, () -> a.variants(5,r));
        a.variants(4,replace(replace(r,1,"chr17"),5,"BRCA1"));
    }

    @Test void reportsMissingOrUnpinnedWorkbookWithoutPublishingAnyResults() throws Exception {
        Path missing = dir.resolve("missing.xlsx");
        Path invalid = Files.writeString(dir.resolve("wrong.xlsx"),"synthetic");
        var log = new ByteArrayOutputStream();
        try (var printer = new PrintStream(log,true,UTF_8)) {
            assertEquals(0,P042Brca.run(new String[]{"--help"},printer,printer));
            assertTrue(log.toString(UTF_8).contains("p042-somatic-qc brca"));
            for (Path path : List.of(missing,invalid)) {
                int expected = path.equals(missing) ? 3 : 2;
                Path out = dir.resolve("result"+expected);
                assertEquals(expected,P042Brca.run(new String[]{"--workbook",path.toString(),
                        "--out",out.toString()},printer,printer));
                assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected==3 ? "SKIP3" : "SHA-256"));
                for (String file : List.of("rows.tsv","summary.tsv","cross.tsv","work"))
                    assertFalse(Files.exists(out.resolve(file)));
            }
        }
    }
}
