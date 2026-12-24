/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class MetalSaigeTest {
    @TempDir Path temp;
    private static final String HEADER =
            "CHR POS MarkerID Allele1 Allele2 AF_Allele2 BETA SE p.value N_case N_ctrl";
    private static final String ROW = "1 123 rs1 C A .2 .2 .1 .0455 20 80";
    private static final String STUDY = "EUR 20 a.tsv";

    private void input(String name, String... lines) throws IOException {
        String text = (String.join("\n",lines) + "\n").replace(' ','\t');
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(temp.resolve(name)))) {
                out.write(text.getBytes(UTF_8));
            }
        } else Files.writeString(temp.resolve(name),text);
    }

    private Path run(int expected, String... cohorts) throws IOException {
        input("manifest.tsv","ancestry cases file",String.join("\n",cohorts));
        Path dir = temp.resolve("output");
        var args = new String[]{"--saige","p191","--studies",temp.resolve("manifest.tsv").toString(),
                "--out",dir.toString()};
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,MetalNative.run(args,console,console),log::toString);
        }
        if (expected == 0) {
            for (String name : List.of("primary.tsv","positions.tsv","studies.tsv","excluded.tsv"))
                assertTrue(Files.isRegularFile(dir.resolve(name)),name);
        } else {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"),log::toString);
            for (String name : List.of("primary.tsv","study-1.tsv","study-2.tsv"))
                assertFalse(Files.exists(dir.resolve(name)),name);
        }
        return dir;
    }

    private static Map<String,String> onlyMarker(Path dir) throws IOException {
        var lines = Files.readAllLines(dir.resolve("primary.tsv"));
        assertEquals(2,lines.size());
        String[] columns = lines.get(0).split("\t",-1), values = lines.get(1).split("\t",-1);
        assertEquals(columns.length,values.length);
        var row = new HashMap<String,String>();
        for (int i = 0; i < columns.length; i++) assertNull(row.put(columns[i],values[i]));
        return row;
    }

    private static void number(Map<String,String> row, String field, double expected) {
        assertEquals(expected,Double.parseDouble(row.get(field)),1e-10,field);
    }

    @Test void mapsEffectAlleleAndPoolsByInverseVarianceInManifestOrder() throws IOException {
        input("a.tsv",HEADER + " N",ROW + " 100");
        input("b.tsv.gz","MarkerID POS CHR Allele2 Allele1 BETA SE p.value AF_Allele2 N_ctrl N_case",
                "rs1 123 1 C A .4 .2 .0455 .6 270 30");
        Path dir = run(0,STUDY,"AFR 31 b.tsv.gz");
        var lines = Files.readAllLines(dir.resolve("study-2.tsv"));
        assertEquals(2,lines.size());
        assertEquals("MARKER\tALLELE1\tALLELE2\tEFFECT\tPVALUE\tN\tSTDERR\tFREQ\tSTRAND",lines.get(0));
        var fields = lines.get(1).split("\t",-1);
        assertEquals(9,fields.length);
        assertEquals(List.of("rs1","C","A","-","+"),List.of(fields[0],fields[1],fields[2],fields[4],fields[8]));
        assertEquals(.4,Double.parseDouble(fields[3]));
        assertEquals(300,Double.parseDouble(fields[5]));
        assertEquals(.2,Double.parseDouble(fields[6]));
        assertEquals(.6,Double.parseDouble(fields[7]));

        var row = onlyMarker(dir);
        assertEquals("rs1",row.get("MarkerName"));
        assertEquals("a",row.get("Allele1"));
        assertEquals("c",row.get("Allele2"));
        assertEquals("+-",row.get("Direction"));
        // After alignment, .2 and -.4 have precisions 100 and 25.
        number(row,"Effect",.08);
        number(row,"StdErr",1 / Math.sqrt(125));
        number(row,"DeclaredN",400);
        number(row,"Freq1",.24);
        number(row,"MinFreq",.2);
        number(row,"MaxFreq",.4);
        number(row,"HetDf",1);
        number(row,"HetChiSq",7.2);
    }

    @Test void excludesIneligibleCohortsBeforeOpeningFilesAndUsesStrictOneSidedFilter() throws IOException {
        input("a.tsv",HEADER,
                "1 100 low C A .004 .1 .1 .317 20 80",
                "1 110 boundary C A .005 .1 .1 .317 20 80",
                "1 120 high C A .996 .1 .1 .317 20 80");
        Path dir = run(0,"EAS 19 absent.tsv","OTH 40 ignored.tsv",STUDY,"MID 50 missing.tsv");
        var row = onlyMarker(dir);
        assertEquals("high",row.get("MarkerName"));
        assertEquals("+",row.get("Direction"));
        number(row,"Freq1",.996);
        assertEquals(2,Files.readAllLines(dir.resolve("study-1.tsv")).size());
        assertFalse(Files.exists(dir.resolve("study-2.tsv")));
    }

    @Test void honorsAuditedRowStatusEvenWhenAnExcludedEstimateLooksValid() throws IOException {
        input("a.tsv",HEADER + " native_status native_reason",
                ROW + " reportable\t",
                "1 456 rs2 C A .2 .2 .1 .0455 20 80 unreportable invalid-original-probability");
        Path dir = run(0,STUDY);
        assertEquals("rs1",onlyMarker(dir).get("MarkerName"));
        assertTrue(Files.readString(dir.resolve("excluded.tsv")).contains("rs2"));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "1 124 rs1 C A .2 .2 .1 .0455 20 80",
            "2 123 rs1 C A .2 .2 .1 .0455 20 80",
            "1 123 rs1 G A .2 .2 .1 .0455 20 80"
    })
    void rejectsDiscordantCoordinatesOrAlleles(String conflict) throws IOException {
        input("a.tsv",HEADER,ROW);
        input("b.tsv",HEADER,conflict);
        run(2,STUDY,"AFR 20 b.tsv");
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "1 123 rs1 C C .2 .2 .1 .0455 20 80",
            "1 123 rs1 C AT .2 .2 .1 .0455 20 80",
            "1 123 rs1 C A 1.2 .2 .1 .0455 20 80",
            "1 123 rs1 C A .2 NaN .1 .0455 20 80",
            "1 123 rs1 C A .2 .2 0 .0455 20 80",
            "1 123 rs1 C A .2 .2 .1 1.5 20 80",
            "1 123 rs1 C A .2 .2 .1 .0455 0 80",
            "1 123 rs1 C A .2 .2 .1 .0455 21 80",
            "1 123 rs1 C A .2 .2 .1 .0455 15.5 80",
            "1 123 rs1 C A .2 .2 .1 .0455 20 0",
            "1 123 rs1 C A .2 .2 .1 .0455 20"
    })
    void invalidSubmittedRowsFailTheWholeRun(String invalid) throws IOException {
        input("a.tsv",HEADER,"1 456 rs2 C A .3 .2 .1 .0455 20 80",invalid);
        run(2,STUDY);
    }

    @Test void rejectsMismatchedN() throws IOException {
        input("a.tsv",HEADER + " N",ROW + " 99");
        run(2,STUDY);
    }

    @Test void rejectsDuplicateMarkers() throws IOException {
        input("a.tsv",HEADER,ROW,ROW);
        run(2,STUDY);
    }

    @Test void rejectsDuplicateColumns() throws IOException {
        input("a.tsv",HEADER + " BETA",ROW + " .2");
        run(2,STUDY);
    }

    @Test void rejectsMissingNamedColumn() throws IOException {
        input("a.tsv",HEADER.replace("AF_Allele2","AF_Allele1"),ROW);
        run(2,STUDY);
    }

    @Test void rejectsPartialAuditSchema() throws IOException {
        input("a.tsv",HEADER + " native_status",ROW + " reportable");
        run(2,STUDY);
    }

    @Test void rejectsUnknownAuditStatus() throws IOException {
        input("a.tsv",HEADER + " native_status native_reason",ROW + " unknown -");
        run(2,STUDY);
    }

    @Test void refusesToSilentlyDropAnEligibleCohortWithNoPassingMarkers() throws IOException {
        input("a.tsv",HEADER,ROW);
        input("b.tsv",HEADER,"1 123 rs1 C A .005 .2 .1 .0455 20 80");
        run(2,STUDY,"AFR 20 b.tsv");
    }

    @Test void skipsMissingEligibleFileWithoutAdmittingAPartialResult() throws IOException {
        input("a.tsv",HEADER,ROW);
        run(3,STUDY,"AFR 20 missing.tsv");
    }
}
