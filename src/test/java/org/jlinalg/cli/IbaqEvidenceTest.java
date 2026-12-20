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

class IbaqEvidenceTest {
    @TempDir Path root;

    private static final String GROUPS =
            "id\tProtein IDs\tiBAQ peptides\tPeptide IDs\tPeptide is razor\tEvidence IDs\tReverse\tPotential contaminant\tOnly identified by site\n"+
            "0\tP;Q\t4\t10;11;12\tTrue;True;False\t0;1;2;3;4;5;6\t\t\t\n"+
            "1\tR\t2\t12;13;14\tTrue;True;True\t6;7;8;9\t\t\t\n";
    private static final String PEPTIDES =
            "id\tProtein group IDs\tUnique (Groups)\tEvidence IDs\n"+
            "10\t0\tyes\t0;1;2;3\n"+
            "11\t0\tyes\t4;5\n"+
            "12\t0;1\tno\t6\n"+
            "13\t1\tyes\t7;8\n"+
            "14\t1\tno\t9\n";
    private static final String EVIDENCE =
            "id\tProtein group IDs\tPeptide ID\tExperiment\tCharge\tIntensity\tModifications\n"+
            "0\t0\t10\tA\t2\t10\tUnmodified\n"+
            "1\t0\t10\tB\t3\t3\tOxidation (M)\n"+
            "2\t0\t10\tB\t4\t7\tUnmodified\n"+
            "3\t0\t10\tA\t2\t2\tAcetyl (Protein N-term)\n"+
            "4\t0\t11\tA\t2\t40\tOxidation (M)\n"+
            "5\t0\t11\tB\t2\t\tPhospho (STY)\n"+
            "6\t0;1\t12\tA\t2\t16\tUnmodified\n"+
            "7\t1\t13\tA\t1\t30\tUnmodified\n"+
            "8\t1\t13\tB\t2\t\tUnmodified\n"+
            "9\t1\t14\tB\t3\t25\tUnmodified\n";

    private String input(String name,String data) throws IOException {
        Path path=root.resolve(name);
        if (data!=null) Files.writeString(path,data);
        return path.toString();
    }

    private Map<String,String[]> run(int expected,String groups,String peptides,String evidence,boolean unique)
            throws IOException {
        Path out=root.resolve("result");
        var args=new ArrayList<>(List.of("ibaq-evidence","--input",input("evidence.txt",evidence),
                "--proteins",input("proteinGroups.txt",groups),"--out",out.toString(),
                "--assignment",unique?"unique":"razor","--charge",unique?"lowest-ge2":"all"));
        if (unique) args.addAll(List.of("--peptides",input("peptides.txt",peptides)));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int code=ReporterQuantCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,code,bytes.toString(StandardCharsets.UTF_8));
        }
        Path result=out.resolve("ibaq.tsv");
        if (expected!=0) {
            String marker=expected==2?"FAIL2":"SKIP3";
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(result));
            assertFalse(Files.exists(out.resolve("protein-groups.tsv")));
            return Map.of();
        }
        var lines=Files.readAllLines(result);
        assertArrayEquals(new String[]{"group_id","sample","selected_charge","sum_intensity",
                "numerator","observable_peptides","ibaq"},Arrays.copyOf(lines.get(0).split("\t"),7));
        var rows=new HashMap<String,String[]>();
        for (var line:lines.subList(1,lines.size())) {
            String[] row=line.split("\t",-1);
            assertNull(rows.put(row[0]+"/"+row[1],row),line);
        }
        assertEquals(6,rows.size());
        return rows;
    }

    private static void check(Map<String,String[]> rows,String key,String charge,double sum,double numerator,int count) {
        String[] r=rows.get(key);
        assertNotNull(r,key);
        assertEquals(charge,r[2],key);
        assertEquals(sum,Double.parseDouble(r[3]),1e-12,key);
        assertEquals(numerator,Double.parseDouble(r[4]),1e-12,key);
        assertEquals(count,Integer.parseInt(r[5]),key);
        assertEquals(numerator/count,Double.parseDouble(r[6]),1e-12,key);
    }

    @Test void chargeIsSelectedAcrossAllObservationsAgainForTotal() throws Exception {
        var rows=run(0,GROUPS,PEPTIDES,EVIDENCE,true);
        check(rows,"0/A","2",12,12,4);
        check(rows,"0/B","3",10,3,4);
        check(rows,"0/TOTAL","2",22,12,4);
        // A single surviving group does not make peptide 14 unique. Charge 1 contributes only to the sum.
        check(rows,"1/A","NA",30,0,2);
        check(rows,"1/B","NA",0,0,2);
        check(rows,"1/TOTAL","NA",30,0,2);
    }

    @Test void allChargesCountOnlyAtTheRazorOwner() throws Exception {
        var rows=run(0,GROUPS,null,EVIDENCE,false);
        check(rows,"0/A","ALL",12,12,4);
        check(rows,"0/B","ALL",10,10,4);
        check(rows,"0/TOTAL","ALL",22,22,4);
        check(rows,"1/A","ALL",46,46,2);
        check(rows,"1/B","ALL",25,25,2);
        check(rows,"1/TOTAL","ALL",71,71,2);
    }

    @Test void counterpartExclusionUsesBlankEvidenceFromAnotherExperiment() throws Exception {
        var excluded=run(0,GROUPS,PEPTIDES,EVIDENCE.replace("Phospho (STY)","Deamidation (NQ)"),true);
        check(excluded,"0/A","2",12,12,4);
    }

    @Test void allowedBlankObservationDoesNotRemoveCounterpartsOrSelectItsCharge() throws Exception {
        var rows=run(0,GROUPS,PEPTIDES,EVIDENCE.replace("Phospho (STY)","Unmodified"),true);
        check(rows,"0/A","2",52,52,4);
        check(rows,"0/B","3",10,3,4);
        check(rows,"0/TOTAL","2",62,52,4);
    }

    @ParameterizedTest @ValueSource(strings={"0","-2","1.5"})
    void invalidCharge(String value) throws Exception {
        run(2,GROUPS,PEPTIDES,EVIDENCE.replace("B\t4\t7","B\t"+value+"\t7"),true);
    }

    @ParameterizedTest @ValueSource(strings={"-1","NaN","Infinity"})
    void invalidIntensity(String value) throws Exception {
        run(2,GROUPS,PEPTIDES,EVIDENCE.replace("4\t7\t","4\t"+value+"\t"),true);
    }

    @Test void zeroTheoreticalCount() throws Exception {
        run(2,GROUPS.replace("P;Q\t4","P;Q\t0"),PEPTIDES,EVIDENCE,true);
    }
    @Test void duplicateRazorOwner() throws Exception {
        run(2,GROUPS.replace("True;True;False","True;True;True"),null,EVIDENCE,false);
    }
    @Test void noRazorOwner() throws Exception {
        run(2,GROUPS.replace("True;True;True","False;True;True"),null,EVIDENCE,false);
    }
    @Test void groupOmitsSharedEvidence() throws Exception {
        run(2,GROUPS.replace("6;7;8;9","7;8;9"),PEPTIDES,EVIDENCE,true);
    }
    @Test void evidenceOmitsGroup() throws Exception {
        run(2,GROUPS,PEPTIDES,EVIDENCE.replace("0;1\t12","1\t12"),true);
    }
    @Test void missingReciprocalPeptideLink() throws Exception {
        run(2,GROUPS,PEPTIDES.replace("4;5\n","4\n"),EVIDENCE,true);
    }
    @Test void reassignedPeptide() throws Exception {
        run(2,GROUPS,PEPTIDES,EVIDENCE.replace("0\t11\tA","0\t10\tA"),true);
    }
    @Test void missingEvidence() throws Exception {
        run(3,GROUPS,PEPTIDES,null,true);
    }
    @Test void missingUniqueAssignments() throws Exception {
        run(3,GROUPS,null,EVIDENCE,true);
    }
}
