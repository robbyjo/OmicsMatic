/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class IbaqChargeTest {
    @TempDir Path root;

    private static final String HEADER =
            "id\tProtein IDs\tiBAQ peptides\tPeptide IDs\tPeptide is razor\tEvidence IDs\tReverse\tPotential contaminant\tOnly identified by site"+
            "\tIntensity A\tIntensity B\tIntensity C\tIntensity\tiBAQ A\tiBAQ B\tiBAQ C\tiBAQ\n";
    private static final String P = "0\tP\t4\t10\tTrue\t0;1;2;3;4;5;6;7;8;9;10\t\t\t\t30\t69\t142\t241\t";
    private static final String Q = "1\tQ\t2\t11\tTrue\t11\t\t\t\t18\t0\t0\t18\t9\t0\t0\t9\n";
    private static final String GROUPS = HEADER+P+"7.5\t5\t8\t8\n"+Q;
    private static final String ZERO = HEADER+P.replace("P\t4","P\t0")+"NaN\tNaN\tNaN\tNaN\n"+Q;
    private static final String PEPTIDES =
            "id\tProtein group IDs\tUnique (Groups)\tEvidence IDs\n"+
            "10\t0\tyes\t0;1;2;3;4;5;6;7;8;9;10\n"+
            "11\t1\tyes\t11\n";
    private static final String EVIDENCE =
            "id\tProtein group IDs\tPeptide ID\tExperiment\tCharge\tIntensity\tModifications\n"+
            "0\t0\t10\tA\t1\t24\tUnmodified\n"+
            "1\t0\t10\tA\t1\t6\tUnmodified\n"+
            "2\t0\t10\tA\t2\t0\tUnmodified\n"+
            "3\t0\t10\tA\t3\t\tUnmodified\n"+
            "4\t0\t10\tB\t1\t5\tUnmodified\n"+
            "5\t0\t10\tB\t3\t9\tUnmodified\n"+
            "6\t0\t10\tB\t3\t11\tUnmodified\n"+
            "7\t0\t10\tB\t4\t44\tUnmodified\n"+
            "8\t0\t10\tC\t1\t100\tUnmodified\n"+
            "9\t0\t10\tC\t2\t32\tUnmodified\n"+
            "10\t0\t10\tC\t3\t10\tUnmodified\n"+
            "11\t1\t11\tA\t3\t18\tUnmodified\n";

    private Path run(int expected,String groups,String evidence,String assignment,String... extra) throws IOException {
        Path out=root.resolve("result");
        var args=new ArrayList<>(List.of("ibaq-evidence","--assignment",assignment,"--charge","ge2-or-one",
                "--input",Files.writeString(root.resolve("evidence.txt"),evidence).toString(),
                "--proteins",Files.writeString(root.resolve("proteinGroups.txt"),groups).toString(),"--out",out.toString()));
        if (assignment.equals("unique"))
            args.addAll(List.of("--peptides",Files.writeString(root.resolve("peptides.txt"),PEPTIDES).toString()));
        args.addAll(Arrays.asList(extra));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int code=ReporterQuantCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,code,bytes.toString(StandardCharsets.UTF_8));
        }
        if (expected==2) {
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains("FAIL2"));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
            for (String name:List.of("ibaq.tsv","protein-groups.tsv","comparison.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
        }
        return out;
    }

    private static Map<String,Map<String,String>> cells(Path file) throws IOException {
        var lines=Files.readAllLines(file);
        String[] keys=lines.get(0).split("\t");
        var rows=new HashMap<String,Map<String,String>>();
        for (String line:lines.subList(1,lines.size())) {
            String[] fields=line.split("\t",-1);
            assertEquals(keys.length,fields.length,line);
            var row=new HashMap<String,String>();
            for (int i=0;i<keys.length;i++) row.put(keys[i],fields[i]);
            assertNull(rows.put(row.get("group_id")+"/"+row.get("sample"),row),line);
        }
        assertEquals(8,rows.size());
        return rows;
    }

    private static void signal(Map<String,String> row,String charge,double sum,double numerator) {
        assertEquals("OK",row.get("status"));
        assertEquals(charge,row.get("selected_charge"));
        assertEquals(sum,Double.parseDouble(row.get("sum_intensity")));
        assertEquals(numerator,Double.parseDouble(row.get("numerator")));
        assertEquals(numerator/4,Double.parseDouble(row.get("ibaq")));
    }

    @ParameterizedTest @ValueSource(strings={"razor","unique"})
    void chargeSelectionAndOwnershipAreIndependent(String assignment) throws Exception {
        Path out=run(0,GROUPS,EVIDENCE,assignment,"--compare","reported");
        var rows=cells(out.resolve("ibaq.tsv"));
        signal(rows.get("0/A"),"1",30,30); // A has no positive signal above charge 1.
        signal(rows.get("0/B"),"3",69,20); // Charge 3 wins over 1 and 4 even when charge 2 is absent.
        signal(rows.get("0/C"),"2",142,32);
        signal(rows.get("0/TOTAL"),"2",241,32);
        assertEquals("NO_SIGNAL",rows.get("1/B").get("status"));
        var compared=cells(out.resolve("comparison.tsv"));
        for (var row:compared.values()) {
            assertEquals("true",row.get("intensity_agrees"));
            assertEquals("true",row.get("ibaq_agrees"));
        }
        assertEquals("false",compared.get("0/TOTAL").get("intensity_over_count_agrees"));
    }

    @Test void pooledChargeCanComeFromDifferentExperiments() throws Exception {
        String evidence=EVIDENCE.replace("C\t2\t32","C\t2\t0");
        Path out=run(0,GROUPS,evidence,"razor");
        var rows=cells(out.resolve("ibaq.tsv"));
        signal(rows.get("0/C"),"3",110,10);
        signal(rows.get("0/TOTAL"),"3",209,30);
        assertFalse(Files.exists(out.resolve("comparison.tsv")));
    }

    @Test void zeroCountPreservesSignalsAndSourceMissingness() throws Exception {
        Path out=run(0,ZERO,EVIDENCE,"razor","--zero-count","missing","--compare","reported");
        var rows=cells(out.resolve("ibaq.tsv"));
        var comparison=cells(out.resolve("comparison.tsv"));
        for (String sample:List.of("A","B","C","TOTAL")) {
            var row=rows.get("0/"+sample);
            assertEquals("0",row.get("observable_peptides"));
            assertEquals("NA",row.get("ibaq"));
            assertEquals("ZERO_COUNT",row.get("status"));
            var check=comparison.get("0/"+sample);
            assertEquals("NaN",check.get("reported_ibaq"));
            assertEquals("NA",check.get("ibaq"));
            assertEquals("true",check.get("intensity_agrees"));
            assertEquals("NA",check.get("ibaq_agrees"));
            assertEquals("NA",check.get("intensity_over_count_agrees"));
        }
        assertEquals(241,Double.parseDouble(rows.get("0/TOTAL").get("sum_intensity")));
        assertEquals(32,Double.parseDouble(rows.get("0/TOTAL").get("numerator")));
        assertEquals(9,Double.parseDouble(rows.get("1/A").get("ibaq")));
        var matrix=Files.readAllLines(out.resolve("protein-groups.tsv"));
        assertEquals("Protein IDs\tA\tB\tC",matrix.get(0));
        assertEquals("P\tNA\tNA\tNA",matrix.get(1));
        assertEquals("NA",matrix.get(2).split("\t")[2]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("ZERO_COUNT"));
    }

    @ParameterizedTest @ValueSource(strings={"0","1.5"})
    void finitePublishedValueWithZeroCountIsDiscrepant(String value) throws Exception {
        Path out=run(0,ZERO.replaceFirst("NaN",value),EVIDENCE,"unique","--zero-count","missing","--compare","reported");
        var cell=cells(out.resolve("comparison.tsv")).get("0/A");
        assertEquals("false",cell.get("ibaq_agrees"));
        assertEquals("NA",cell.get("ibaq"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("DISCREPANCY"));
    }

    @Test void defaultRejectsZeroCount() throws Exception {
        run(2,ZERO,EVIDENCE,"razor");
    }

    @ParameterizedTest @ValueSource(strings={"fail","zero","skip"})
    void rejectZeroCountUnlessExplicitlyMissing(String policy) throws Exception {
        run(2,ZERO,EVIDENCE,"razor","--zero-count",policy);
    }

    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","-1"})
    void missingPolicyNeverOverridesInvalidReportedValueWithPositiveCount(String value) throws Exception {
        run(2,GROUPS.replace("7.5",value),EVIDENCE,"razor","--zero-count","missing","--compare","reported");
    }

    @Test void zeroCountDoesNotExcuseNegativeSignal() throws Exception {
        run(2,ZERO,EVIDENCE.replace("C\t2\t32","C\t2\t-32"),"razor","--zero-count","missing");
    }

    @Test void negativeCountIsInvalidEvenWithMissingPolicy() throws Exception {
        run(2,ZERO.replace("P\t0","P\t-1"),EVIDENCE,"razor","--zero-count","missing");
    }
}
