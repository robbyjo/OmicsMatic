/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkNativeDosageTest {
    @TempDir Path folder;
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"ALT dosage\">\n"
            + "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype probabilities\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\tg\th\ti\n";
    private static final String SITE = "1\t12\tv\tA\tG\t.\tPASS\t.\t";
    private static final String DS = "DS\t0.5\t1\t1.5\t2\t0.5\t1\t1.5\t2\t.\n";
    private static final String GP4 = "\t0.5,0.5,0\t0.25,0.5,0.25\t0,0.5,0.5\t0,0,1";
    // Reverse cohort order and give i an extreme trait to expose an incorrect join or denominator.
    private static final String COHORT = "FID\tIID\tTRAIT\tPC\n0\ti\t1000\tNA\n"
            + "0\th\t4\t1\n0\tg\t3\t0\n0\tf\t2\t0\n0\te\t1\t1\n"
            + "0\td\t6\t1\n0\tc\t5\t0\n0\tb\t4\t0\n0\ta\t3\t1\n";

    @Test void fractionalDosagesKeepCommonAltAsEffectAndExcludeMissing() throws Exception {
        var rows = fit("fractional","DS",HEADER + SITE + DS,COHORT,"none",0);
        assertEquals(1,rows.size());
        checkLinear(rows.get(0));
    }

    @Test void probabilityTriplesProduceAdditiveDosages() throws Exception {
        String gp = "GP" + GP4 + GP4 + "\t.,.,.\n";
        checkLinear(fit("probabilities","GP",HEADER + SITE + gp,COHORT,"none",0).get(0));
    }

    @Test void zeroProbabilityMassIsMissingEvenWithCalledGT() throws Exception {
        String calls = ("0/0:0.5,0.5,0\t0/1:0.25,0.5,0.25\t1/1:0,0.5,0.5\t1/1:.\t").repeat(2);
        String gp = "GT:GP\t" + calls + "1/1:0,0,0\n";
        checkLinear(fit("zeroMass","GP",HEADER + SITE + gp,COHORT,"none",0).get(0));
    }

    @Test void useCalledGenotypeOnlyForMissingDosage() throws Exception {
        // a's valid DS must win over GT. h has a usable GT. i has neither.
        String values = "GT:DS\t0/0:0.5\t0/1:1\t1/1:1.5\t1/1:2\t0/1:0.5"
                + "\t0/1:1\t0/1:1.5\t1/1:.\t./.:.\n";
        checkLinear(fit("fallback","DS",HEADER + SITE + values,COHORT,"none",0).get(0));
    }

    @Test void selectedMissingCovariateExcludesAnOtherwiseCalledSample() throws Exception {
        var row = fit("covariate","DS",HEADER + SITE + DS.replace("\t.\n","\t2\n"),COHORT,"PC",0).get(0);
        assertEquals("PASS",row.get("STATUS"));
        assertEquals("8",row.get("OBS_CT"));
        assertEquals(2,number(row,"BETA"),1e-10);
        // PC is orthogonal to centered dosage and to the residuals. Residual df drops to five.
        assertEquals(.8,number(row,"SE"),1e-10);
    }

    @Test void monomorphicMarkerDoesNotInvalidateReportableMarker() throws Exception {
        String flat = "1\t13\tflat\tC\tT\t.\tPASS\t.\tDS\t0\t0\t0\t0\t0\t0\t0\t0\t.\n";
        var rows = fit("both","DS",HEADER + SITE + DS + flat,COHORT,"none",0);
        assertEquals(2,rows.size());
        checkLinear(rows.stream().filter(r -> "v".equals(r.get("ID"))).findFirst().orElseThrow());
        var status = rows.stream().filter(r -> "flat".equals(r.get("ID"))).findFirst().orElseThrow().get("STATUS");
        assertFalse(status.isBlank());
        assertNotEquals("PASS",status);
    }

    @Test void duplicateIdentitiesFailWithoutPublishingPartialRows() throws Exception {
        String vcf = HEADER + SITE + DS;
        fit("duplicateMarker","DS",vcf + SITE.replace("\t12\t","\t18\t") + DS,COHORT,"none",2);
        fit("duplicateSample","DS",vcf.replace("\ta\tb\t","\ta\ta\t"),COHORT,"none",2);
        fit("duplicateCohort","DS",vcf,COHORT + "0\ta\t3\t1\n","none",2);
    }

    @Test void malformedFieldsFailEvenAfterAValidMarker() throws Exception {
        String second = "1\t15\tbad\tA\tC\t.\tPASS\t.\t";
        for (String bad : List.of("2.1","-0.5","NaN"))
            fit("badDS"+bad,"DS",HEADER + SITE + DS + second + DS.replaceFirst("0\\.5",bad),COHORT,"none",2);
        String gp = "GP" + GP4 + GP4 + "\t.\n";
        for (String bad : List.of("0.5,0.5","-0.5,1,0.5","0.5,NaN,0.5"))
            fit("badGP"+bad,"GP",HEADER + SITE + gp + second + gp.replace("0.5,0.5,0",bad),COHORT,"none",2);
    }

    @Test void missingVcfSkipsAnalysis() throws Exception {
        fit("skip","DS",null,COHORT,"none",3);
    }

    @Test void dosageHelpOffersTheNativeEngine() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(0,PlinkToolsCli.run(new String[]{"--task","dosage","--help"},stream,stream));
        }
        assertTrue(log.toString().contains("--engine native"),log::toString);
    }

    private static void checkLinear(Map<String,String> row) {
        assertEquals("PASS",row.get("STATUS"));
        assertEquals("v",row.get("ID"));
        assertEquals("A",row.get("REF"));
        assertEquals("G",row.get("ALT"));
        assertEquals("G",row.get("A1"));
        assertEquals("8",row.get("OBS_CT"));
        assertEquals(.625,number(row,"A1_FREQ"),1e-12);
        // y = 1 + 2x + e, with e = +1 in a..d and -1 in e..h. Sxx=2.5, SSE=8.
        assertEquals(2,number(row,"BETA"),1e-10);
        assertEquals(Math.sqrt(8.0/15),number(row,"SE"),1e-10);
        assertEquals(.033797787500091,number(row,"P"),1e-10); // two-sided t(6), t^2=7.5
    }

    private static double number(Map<String,String> row,String key) {
        return Double.parseDouble(row.get(key));
    }

    private List<Map<String,String>> fit(String name,String field,String contents,String table,
                                         String covariates,int code) throws Exception {
        Path vcf = folder.resolve(name+".vcf");
        if (contents != null) Files.writeString(vcf,contents);
        Path cohort = Files.writeString(folder.resolve(name+".tsv"),table);
        Path dir = folder.resolve(name);
        String[] args = {"--task","dosage","--operation","glm","--engine","native",
                "--vcf",vcf.toString(),"--dosage",field,"--cohort",cohort.toString(),
                "--binary-coding","none","--model","linear","--covariates",covariates,
                "--out",dir.toString(),"--no-config","--no-log"};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,PlinkToolsCli.run(args,stream,stream),log::toString);
        }
        Path result = dir.resolve("results.tsv");
        if (code != 0) {
            assertFalse(Files.exists(result));
            assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"),log::toString);
            return List.of();
        }
        try (var rows = AnalysisFileSupport.open(result,"ID","REF","ALT","A1","A1_FREQ","OBS_CT",
                "BETA","SE","P","FIRTH","STATUS")) {
            return rows.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }
}
