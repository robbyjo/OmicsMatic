/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class PlinkDosageQcTest {
    @TempDir Path dir;
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = "ID\tBETA\tSE\tP\tMAF\tINFO\n";
    private static final String PASS = "v\t1\t.05\t.05\t.2\t.9\n";

    private Path file(String name, String contents) throws IOException {
        return Files.writeString(dir.resolve(name),contents);
    }

    private Path qc(String contents, int cases, int controls) throws IOException {
        Path out = Files.createTempDirectory(dir,"qc");
        PlinkDosageQc.run(Files.writeString(out.resolve("input.tsv"),contents),out,cases,controls,manifest,warnings);
        return out;
    }

    @Test void exactThresholdsAndOriginalOrder() throws IOException {
        String header = "A1\tP\tID\tSE\tA2\tINFO\tBETA\tMAF\n";
        String first = "A\t1e-500\tz\t.2\tT\t.30\t-5.00\t.5\n";
        String second = "C\t1\ta\t.1\tG\t.5\t+5e0\t.100000000000000000001\n";
        Path out = qc(header + first
                + "G\t0\tat\t1\tA\t.5\t5\t.1\n"
                + "T\t.3\tbelow\t1\tC\t.5\t1\t.099999999999999999999\n"
                + second
                + "T\t0\tlowinfo\t1\tA\t.299999999999999999999\t2\t.4\n"
                + "A\t1\tlarge\t.1\tG\t.5\t-5.000000000000000000001\t.5\n",150,50);
        assertEquals(header+first+second,Files.readString(out.resolve("qualified.tsv")));
        List<String> ledger = Files.readAllLines(out.resolve("cohort-qc.tsv"));
        assertEquals("ID\tEFFECTIVE_COUNT\tSTATUS",ledger.get(0));
        assertEquals("z\t15\tPASS",ledger.get(1));
        assertEquals("at\t5\tEFFECTIVE_COUNT_LE_5",ledger.get(2));
        assertTrue(ledger.get(3).endsWith("\tEFFECTIVE_COUNT_LE_5"));
        assertTrue(ledger.get(4).endsWith("\tPASS"));
        assertTrue(ledger.get(5).endsWith("\tINFO_LT_0.3"));
        assertTrue(ledger.get(6).endsWith("\tABS_BETA_GT_5"));
        assertEquals(Map.of("examined",6,"passed",2,"excluded",4,"cases",150,"controls",50),manifest);
        assertTrue(warnings.get(0).contains("cohort-qc.tsv"));
    }

    @Test void missingAndMultipleReasons() throws IOException {
        Path out = qc(HEADER+"x\tNA\t.\tNA\t.\tNA\ny\t6\t1\t.\t0\t.1\nz\t1\tNA\t1\t.5\t1\n",50,90);
        assertEquals(HEADER,Files.readString(out.resolve("qualified.tsv")));
        assertEquals(List.of("ID\tEFFECTIVE_COUNT\tSTATUS",
                "x\t.\tMISSING_BETA,MISSING_SE,MISSING_P,MISSING_MAF,MISSING_INFO",
                "y\t0\tMISSING_P,ABS_BETA_GT_5,INFO_LT_0.3,EFFECTIVE_COUNT_LE_5",
                "z\t50\tMISSING_SE"),Files.readAllLines(out.resolve("cohort-qc.tsv")));
        assertTrue(warnings.get(0).contains("No variants passed"));
    }

    @Test void caseControlSymmetryAndLargeCounts() throws IOException {
        String input = HEADER+"hi\t0\t1\t0\t.5\t1\n";
        Path out = qc(input,Integer.MAX_VALUE,Integer.MAX_VALUE);
        assertEquals("hi\t2147483647\tPASS",Files.readAllLines(out.resolve("cohort-qc.tsv")).get(1));
        assertTrue(warnings.isEmpty());
        Path a = qc(HEADER+PASS,30,200), b = qc(HEADER+PASS,200,30);
        assertEquals(-1L,Files.mismatch(a.resolve("cohort-qc.tsv"),b.resolve("cohort-qc.tsv")));
    }

    @Test void invalidSummaryRowsFailEvenWhenAnotherFieldIsMissing() {
        for (String bad : List.of("",HEADER,HEADER+PASS+PASS,HEADER+PASS+"x\t2\n",
                HEADER.replace("SE","SIGMA")+PASS,HEADER.strip()+"\tX\tX\n"+PASS.strip()+"\t1\t2\n",
                HEADER+"\t1\t1\t1\t.2\t.9\n",HEADER+".\t1\t1\t1\t.2\t.9\n",HEADER+"NA\t1\t1\t1\t.2\t.9\n",
                HEADER+"A\tNA\t0\t1\t.2\t.9\n",HEADER+"A\t1\t1\t-0.1\t.2\t.9\n",
                HEADER+"A\t1\t1\t1.00000000000000001\t.2\t.9\n",HEADER+"A\t1\t1\t0\t.50000000000000001\t.9\n",
                HEADER+"A\t1\t1\t0\t-.1\t.9\n",HEADER+"A\t1\t1\t.\t.2\t1.1\n",HEADER+"A\t1\t1\t.\t.2\t-.1\n",
                HEADER+"A\tNaN\t1\t0\t.2\t1\n",HEADER+"A\t1\tInfinity\t0\t.2\t1\n"))
            assertThrows(IOException.class,() -> qc(bad,100,100),bad);
        assertThrows(IOException.class,() -> qc(HEADER+PASS,0,100));
        assertThrows(IOException.class,() -> qc(HEADER+PASS,100,-1));
    }

    @Test void joinsInPsamOrderAndReportsAllReasons() throws IOException {
        Path psam = file("panel.psam","##version\n#FID IID SEX\nF a 1\nF b 2\nF c 2\nF d 1\nF e 1\nF f 2\nF g 2\nF h 2\nG a 2\n");
        Path cohort = file("sample.tsv","#FID\tIID\tTRAIT\tage\tother\tPC\n"
                + "G\ta\t1\t25\tTEXT\t.3\nF\ta\t0\t30\tTEXT\t.4\nF\th\t.\t20\tTEXT\tNA\n"
                + "F\tc\t1\t32\tTEXT\t.5\nF\td\t.\t31\tTEXT\t.4\nF\te\t1\tNA\tTEXT\t.1\n"
                + "F\tf\t0\t33\tTEXT\t.7\nF\tg\t1\t34\tTEXT\t.6\n");
        var result = PlinkDosageCohort.prepare(psam,cohort,dir,"firth-fallback","0/1","PC,age",warnings);
        assertEquals(new PlinkDosageCohort.Info(9,5,3,List.of("C1","C2")),result);
        assertEquals("#FID\tIID\nF\ta\nF\tc\nF\tf\nF\tg\nG\ta\n",Files.readString(dir.resolve("keep.tsv")));
        assertEquals("#FID\tIID\tTRAIT\nF\ta\t1\nF\tc\t2\nF\tf\t1\nF\tg\t2\nG\ta\t2\n",
                Files.readString(dir.resolve("phenotype.tsv")));
        assertTrue(Files.readString(dir.resolve("covariates.tsv")).startsWith("#FID\tIID\tC1\tC2\nF\ta\t0.4\t30.0\n"));
        var ledger = Files.readAllLines(dir.resolve("sample-ledger.tsv"));
        assertEquals(10,ledger.size());
        assertEquals("2\tF\tb\tNOT_IN_COHORT\t.",ledger.get(2));
        assertEquals("4\tF\td\tMISSING_TRAIT\t.",ledger.get(4));
        assertEquals("5\tF\te\tMISSING_COVARIATE\tC2",ledger.get(5));
        assertEquals("8\tF\th\tMISSING_TRAIT_AND_COVARIATE\tC1",ledger.get(8));
        assertTrue(warnings.get(0).contains("sample-ledger.tsv"));
    }

    @Test void iidOnlyPsamUsesZeroFamilyAndLeavesNumericTraitsIntact() throws IOException {
        Path psam = file("panel.psam","#IID\tSEX\na\t1\nb\t2\nc\t1\n");
        Path cohort = file("input.tsv","FID\tIID\tTRAIT\n0\tc\t-9\n0\tb\t.4\n0\ta\t-.3\n");
        var info = PlinkDosageCohort.prepare(psam,cohort,dir,"linear","none","none",warnings);
        assertEquals(new PlinkDosageCohort.Info(3,3,0,List.of()),info);
        assertEquals("#FID\tIID\tTRAIT\n0\ta\t-0.3\n0\tb\t0.4\n0\tc\t-9.0\n",
                Files.readString(dir.resolve("phenotype.tsv")));
        assertFalse(Files.exists(dir.resolve("covariates.tsv")));
        assertTrue(warnings.isEmpty());
    }

    @Test void invalidCohortKeysValuesAndModelsFail() throws IOException {
        String header = "FID\tIID\tTRAIT\n", valid = "F\ta\t1\nF\tb\t2\nF\tc\t1\n";
        Path psam = file("panel.psam","#FID IID\nF a\nF b\nF c\n");
        for (String bad : List.of(valid+"F\td\t1\n",valid+"F\tb\t1\n",valid.replace("\t2","\t0"),
                valid.replace("\t2","\t1"),valid.replace("\t2","\tNaN"),valid.replace("\t2","\tNA"),
                valid.replace("\t2","\t1.0000000000000000000000001"))) {
            Path cohort = file("input.tsv",header+bad);
            assertThrows(IOException.class,() -> PlinkDosageCohort.prepare(psam,cohort,dir,"logistic","1/2","none",warnings));
        }
        Path validTable = file("valid.tsv",header+valid);
        Path duplicate = file("dup.psam","#FID IID\nF a\nF b\nF c\nF b\n");
        assertThrows(IOException.class,() -> PlinkDosageCohort.prepare(duplicate,validTable,dir,"firth","1/2","none",warnings));
        assertThrows(IOException.class,() -> PlinkDosageCohort.prepare(psam,validTable,dir,"linear","1/2","none",warnings));
        assertThrows(IOException.class,() -> PlinkDosageCohort.prepare(psam,validTable,dir,"linear","none","absent",warnings));
        Path constant = file("constant.tsv",header+valid.replace("\t2","\t1"));
        assertThrows(IOException.class,() -> PlinkDosageCohort.prepare(psam,constant,dir,"linear","none","none",warnings));
        assertEquals(1,PlinkDosageCohort.prepare(psam,validTable,dir,"firth","1/2","none",warnings).cases());
    }
}
