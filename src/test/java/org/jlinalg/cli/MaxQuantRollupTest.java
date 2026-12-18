/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantRollupTest {
    @TempDir Path dir;
    private final Map<String,Path> data = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private static final String P = "id\tProtein group IDs\tUnique (Groups)\tEvidence IDs";
    private static final String G = "Protein IDs\tid\tReverse\tPotential contaminant\tOnly identified by site\t"+
            "Peptide IDs\tPeptide is razor\tUnique peptides\tRazor + unique peptides\n";
    private static final String A = "g1\t7\t\t+\t\t11;13;15\tTrue;False;True\t1\t2\n";
    private static final String B = "g2\t9\t+\t\t\t13\tTrue\t0\t1\n";
    private static final String E = "id\tPeptide ID\tMS/MS IDs\tType";
    private static final String H = "\t"+String.join("\t",MaxQuantRollup.NAMES)+"\n";

    private static String values(int x) {
        return ("\t"+x).repeat(10)+("\t"+(x*2)).repeat(10)+("\t"+(x>0?1:0)).repeat(10)+"\n";
    }

    private void add(String key,String s) throws IOException {
        data.put(key,Files.writeString(dir.resolve(key),s));
    }

    private void inputs() throws IOException {
        add("groups",G+A+B);
        add("peptides",P+H+"11\t7\tyes\t31;32"+values(20)+"13\t7;9\tno\t33"+values(4)+"15\t7\tno\t"+values(0));
    }

    private Map<String,Long> run(String mode) throws IOException {
        return MaxQuantRollup.aggregate(data,mode,dir,warnings);
    }

    private String[] first() throws IOException {
        return Files.readAllLines(dir.resolve("protein-groups.tsv")).get(1).split("\t");
    }

    @Test void uniqueDoesNotMeanOneSurvivingLink() throws IOException {
        inputs();
        var s=run("unique");
        assertEquals(1L,s.get("selected"));
        assertEquals(1L,s.get("nonunique_single_group"));
        assertEquals(1L,s.get("groups_with_signal"));
        assertFalse(warnings.isEmpty());
        assertEquals("+",first()[3]);
        assertEquals("20.0",first()[8]);
        assertEquals("40.0",first()[18]);
        assertEquals("1",first()[28]);
    }

    @Test void razorUsesOnlyOneOwner() throws IOException {
        inputs();
        var s=run("razor");
        assertEquals(3L,s.get("selected"));
        assertEquals(2L,s.get("groups_with_signal"));
        assertEquals("20.0",first()[8]);
        assertEquals("4.0",Files.readAllLines(dir.resolve("protein-groups.tsv")).get(2).split("\t")[8]);
    }

    @Test void evidenceIncludesMatchedSignalAndIgnoresPrintedPeptideValues() throws IOException {
        inputs();
        add("evidence",E+H+"31\t11\t2;3\tMULTI-MSMS"+values(9)+"32\t11\t\tMULTI-MATCH-MSMS"+
                values(5)+"33\t13\t\tMULTI-MATCH"+values(0));
        var s=run("unique");
        assertEquals(1L,s.get("unlinked_with_signal"));
        assertEquals(2L,s.get("linked_spectra"));
        assertEquals("14.0",first()[8]);
        assertEquals("2",first()[28]);
    }

    @Test void noRazorOwner() throws IOException {
        inputs();
        add("groups",G+A+B.replace("True","False").replace("0\t1","0\t0"));
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void duplicatedOwnership() throws IOException {
        inputs();
        add("groups",G+A.replace("False","True").replace("1\t2","1\t3")+B);
        assertThrows(IOException.class,()->run("razor"));
    }

    @Test void orphanEvidence() throws IOException {
        inputs();
        add("evidence",E+H+"31\t11\t1\tMSMS"+values(0)+"32\t11\t2\tMSMS"+values(2)+
                "33\t13\t4\tMSMS"+values(4)+"34\t13\t5\tMSMS"+values(1));
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void duplicatedSpectrum() throws IOException {
        inputs();
        add("evidence",E+H+"31\t11\t1\tMSMS"+values(1)+"32\t11\t1\tMSMS"+values(2));
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void inconsistentEvidenceAssignment() throws IOException {
        inputs();
        add("evidence",E+H+"31\t13\t1\tMSMS"+values(1));
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void directSignalWithoutMatchingIsInvalid() throws IOException {
        inputs();
        add("evidence",E+H+"31\t11\t\tMSMS"+values(9));
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void incompleteTables() throws IOException {
        inputs();
        add("groups",G+A);
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void noInferredIds() throws IOException {
        inputs();
        add("groups",G+A.replace("11;13","11;14")+B);
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void flagsAreParallel() throws IOException {
        inputs();
        add("groups",G+A.replace("True;False","True")+B);
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void repeatedIdInList() throws IOException {
        inputs();
        add("groups",G+A.replace("11;13","11;11")+B);
        assertThrows(IOException.class,()->run("unique"));
    }

    @Test void rejectsUnboundedValues() throws IOException {
        inputs();
        for (String bad : List.of("NA","NaN","Infinity","-2","1e999","0x1p3")) {
            add("peptides",P+H+"11\t7\tyes\t31;32"+values(1).replaceFirst("1",bad));
            var ex=assertThrows(IOException.class,()->run("unique"));
            assertTrue(ex.getMessage().contains("measurement"),ex.getMessage());
        }
    }

    @Test void countsAreIntegers() throws IOException {
        inputs();
        add("peptides",P+H+"11\t7\tyes\t31;32"+values(1).stripTrailing()+".5\n");
        assertTrue(assertThrows(IOException.class,()->run("unique")).getMessage().contains("integer"));
    }

    @Test void rejectExtraReporterChannel() throws IOException {
        inputs();
        add("peptides",P+"\tReporter intensity 0"+H);
        assertTrue(assertThrows(IOException.class,()->run("unique")).getMessage().contains("TMT10"));
    }
}
