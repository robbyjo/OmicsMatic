/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.UUID;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PolysolverSelectionTest {
    @TempDir Path root;
    private static final String A="HLA-A\thla_a_01_01_01_01\thla_a_02_01_01_01\n";
    private static final String B="HLA-B\thla_b_07_02\thla_b_44_101_01\n";
    private static final String C="HLA-C\thla_c_04_01_01\thla_c_04_01_01\n";
    private static final String HOM_A="HLA-A\thla_a_01_01_01_01\thla_a_01_01_01_01\n";
    private static final String HOM_B="HLA-B\thla_b_07_02\thla_b_07_02\n";
    private static final String HET_C="HLA-C\thla_c_04_01_01\thla_c_07_01\n";

    private Path invoke(int expected,Path pooled,Path normal) throws IOException {
        var dir=root.resolve(UUID.randomUUID().toString());
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,PolysolverCli.run(new String[]{"select","--pooled",pooled.toString(),
                    "--normal",normal.toString(),"--out",dir.toString()},stream,stream),log::toString);
        }
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        for (String token:List.of("hla_a_","hla_b_","hla_c_","PRIVATE_CONTENT")) {
            assertFalse(log.toString().contains(token));
            assertFalse(warnings(dir).contains(token));
        }
        if (expected!=0) for (String f:List.of("selection.tsv","comparison.tsv","candidate.hla.txt"))
            assertFalse(Files.exists(dir.resolve(f)));
        return dir;
    }

    private Path run(int code,String pooled,String normal) throws IOException {
        return invoke(code,Files.writeString(root.resolve("pooled.txt"),pooled),
                Files.writeString(root.resolve("normal.txt"),normal));
    }

    private static String warnings(Path dir) throws IOException {
        return Files.readString(dir.resolve("WARNINGS.md"));
    }

    private static List<Map<String,String>> rows(Path dir,String stem) throws IOException {
        try (var table=AnalysisFileSupport.open(dir.resolve(stem+".tsv"))) {
            return table.stream().map(org.apache.commons.csv.CSVRecord::toMap).toList();
        }
    }

    private static Map<String,String> result(Path dir,String decision,String source) throws IOException {
        var summary=rows(dir,"selection");
        assertEquals(1,summary.size());
        assertEquals(3,rows(dir,"comparison").size());
        var row=summary.get(0);
        assertEquals(decision,row.get("decision"));
        assertEquals(source,row.get("candidate_source"));
        if (source.equals("NONE")) {
            assertTrue(warnings(dir).contains("NO_RESULT"));
            assertFalse(Files.exists(dir.resolve("candidate.hla.txt")));
        }
        return row;
    }

    @Test void chooseWholePooledProfile() throws IOException {
        var dir=run(0,A+B+C,HOM_A+B+C);
        var r=result(dir,"MORE_HETEROZYGOUS","POOLED");
        assertEquals("2",r.get("pooled_het_full"));
        assertEquals("1",r.get("normal_het_full"));
        assertEquals("POOLED",r.get("more_heterozygous_full"));
        assertEquals("POOLED",r.get("more_heterozygous_two_field"));
        assertEquals("2",r.get("matching_loci_two_field"));
        assertEquals(A+B+C,Files.readString(dir.resolve("candidate.hla.txt")));
        assertEquals("hla_a_01_01_01_01",rows(dir,"comparison").get(0).get("normal_2"));
        assertTrue(warnings(dir).contains("HLA-A differs"));
        assertTrue(warnings(dir).contains("No final adjudication"));
    }

    @Test void higherNormalCountIsVisibleAndWarned() throws IOException {
        var dir=run(0,HOM_A+HOM_B+C,A+B+C);
        var r=result(dir,"MORE_HETEROZYGOUS","NORMAL");
        assertEquals("NORMAL",r.get("more_heterozygous_two_field"));
        assertEquals(A+B+C,Files.readString(dir.resolve("candidate.hla.txt")));
        assertTrue(warnings(dir).contains("beyond the P137 observation"));
    }

    @Test void tiedIdenticalSetsAreConcordantIgnoringOrder() throws IOException {
        var dir=run(0,C+B+A,"HLA-A\thla_a_02_01_01_01\thla_a_01_01_01_01\n"+B+C);
        var r=result(dir,"CONCORDANT","POOLED");
        assertEquals("3",r.get("matching_loci_full"));
        assertEquals("TIE",r.get("more_heterozygous_full"));
        assertEquals(A+B+C,Files.readString(dir.resolve("candidate.hla.txt")));
        assertEquals("hla_a_02_01_01_01",rows(dir,"comparison").get(0).get("normal_1"));
        assertEquals("SAME",rows(dir,"comparison").get(0).get("comparison_full"));
    }

    @Test void sameFileIsNotIndependent() throws IOException {
        var p=Files.writeString(root.resolve("both.txt"),A+B+C);
        var dir=invoke(0,p,p);
        result(dir,"CONCORDANT","POOLED");
        assertTrue(warnings(dir).contains("Same file"));
    }

    @Test void numericFieldProjectionPreservesExpressionCodesInFullName() throws IOException {
        for (String suffix:List.of("n","l","s","c","a","q")) {
            String x="HLA-A\thla_a_01_01\thla_a_01_01"+suffix+"\n";
            String y="HLA-A\thla_a_01_01\thla_a_01_01\n";
            var dir=run(0,x+B+C,y+B+C);
            var r=result(dir,"MANUAL_REVIEW","NONE");
            assertEquals("POOLED",r.get("more_heterozygous_full"));
            assertEquals("TIE",r.get("more_heterozygous_two_field"));
            var first=rows(dir,"comparison").get(0);
            assertEquals("yes",first.get("pooled_het_full"));
            assertEquals("no",first.get("pooled_het_two_field"));
            assertEquals("hla_a_01_01"+suffix,first.get("pooled_2"));
        }
    }

    @Test void synonymousFieldDifferenceIsUnresolved() throws IOException {
        var dir=run(0,A.replace("02_01_01_01","01_01_02_01")+B+C,HOM_A+B+C);
        var r=result(dir,"MANUAL_REVIEW","NONE");
        assertEquals("3",r.get("matching_loci_two_field"));
        assertEquals("2",r.get("matching_loci_full"));
    }

    @Test void divergentTiesDoNotPickOne() throws IOException {
        var dir=run(0,A+B+C,A.replace("02_01_01_01","03_01")+B+C);
        var r=result(dir,"MANUAL_REVIEW","NONE");
        assertEquals("TIE",r.get("more_heterozygous_full"));
        assertEquals("TIE",rows(dir,"comparison").get(0).get("comparison_full"));
    }

    @Test void mixedDirectionGainsDoNotCreateCompositeProfile() throws IOException {
        var dir=run(0,A+B+C,HOM_A+HOM_B+HET_C);
        var r=result(dir,"MANUAL_REVIEW","NONE");
        assertEquals("POOLED",r.get("more_heterozygous_full"));
        assertEquals("POOLED",r.get("more_heterozygous_two_field"));
        assertEquals("NORMAL",rows(dir,"comparison").get(2).get("comparison_full"));
    }

    @Test void lackOfSharedAlleleRequiresReviewEvenWhenCountsFavorPooled() throws IOException {
        var dir=run(0,A+B+C,HOM_A.replace("01_01_01_01","07_02")+B+C);
        var r=result(dir,"MANUAL_REVIEW","NONE");
        assertEquals("POOLED",r.get("more_heterozygous_full"));
        assertEquals("NO_SHARED_ALLELE",rows(dir,"comparison").get(0).get("comparison_full"));
    }

    @Test void compressedInputAndFinalLineWithoutNewline() throws IOException {
        Path p=root.resolve("pooled.txt.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(p))) {
            out.write((A+B+C).stripTrailing().getBytes(StandardCharsets.UTF_8));
        }
        var dir=invoke(0,p,Files.writeString(root.resolve("normal.txt"),HOM_A+B+C));
        result(dir,"MORE_HETEROZYGOUS","POOLED");
    }

    @Test void rejectMalformedLociAndNoCalls() throws IOException {
        for (String bad:List.of(A+B,A+B+A,A+B+C+C,A+B+C+"\n",A+B+C.replace("HLA-C","HLA-D"),
                A+B+C.replace("hla_c","hla_b"),"locus\tallele1\tallele2\n"+A+B+C,
                A+B+"HLA-C\thla_c_04_01_01\t\n",A+B+C.replace("hla_c_04_01_01","NA"),A+B+C.stripTrailing()+"\tignored\n"))
            run(2,bad,A+B+C);
        for (String bad:List.of("PRIVATE_CONTENT","hla_a_01","hla_a_01_01_01_01_01","hla_a_01_1","hla_a_01_00",
                "hla_a_01_01q_02","hla_a_01_01g","hla_a_01_01N","hla_a_01_01/02","hla_a_01_01 ","HLA-A*01:01"))
            run(2,A+B+C,A.replace("hla_a_02_01_01_01",bad)+B+C);
    }

    @Test void unavailableFileSkipsWithoutProducts() throws IOException {
        invoke(3,Files.writeString(root.resolve("pooled.txt"),A+B+C),root.resolve("missing.txt"));
    }
}
