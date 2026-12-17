/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class TidyverseCliTest {
    @TempDir Path root;
    private Path out;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private static final String PATIENTS = "PATIENT_ID\tSITE\nP\tA\nU\tZ\n";
    private static final String SAMPLES = "SAMPLE_ID\tPATIENT_ID\tTUMOR_PURITY\tONCOTREE_CODE\tSITE\n"
            + "s2\tP\t10\tCOAD\tB\ns1\tP\t11\tIDC\tC\ns3\tM\t45\tUM\tD\n";
    private static final String MUTATIONS = "Tumor_Sample_Barcode\tHugo_Symbol\tChromosome\tStart_Position"
            + "\tEnd_Position\tReference_Allele\tTumor_Seq_Allele1\tt_alt_count\tt_ref_count\tHGVSp_Short\n";
    private static final String CLASSIFIED = "sample\ttumor_type\tgene\tgenotype\tclass\ttype\tMET_COUNT\ttag\n";

    private static String variant(String id, String alt, String ref) {
        return id + "\tG\tX\t4\t5\tA\tT\t" + alt + "\t" + ref + "\tx\n";
    }

    private void write(String name, String value) throws IOException {
        Files.writeString(root.resolve(name),value);
    }

    @BeforeEach void fixture() throws IOException {
        out = root.resolve("out");
        write("patients", PATIENTS);
        write("samples", SAMPLES);
        write("mutations", MUTATIONS + variant("s2","1","2").repeat(2) + variant("s1","0","0")
                + variant("s1","NA","2") + variant("s3","1","2").repeat(2) + variant("none","1","1"));
    }

    private int run(String... args) {
        var options = new ArrayList<>(Arrays.asList(args));
        options.add("--out"); options.add(out.toString());
        var stream = new PrintStream(log);
        return TidyverseCli.run(options.toArray(String[]::new),stream,stream);
    }

    private int prepare(String cohort, int skip) {
        return run("prepare","--cohort",cohort,"--patients",root.resolve("patients").toString(),
                "--samples",root.resolve("samples").toString(),"--mutations",root.resolve("mutations").toString(),
                "--skip",Integer.toString(skip));
    }

    private int propensity() {
        return run("propensity","--classified",root.resolve("data").toString());
    }

    private int survival(String gene) {
        return run("survival","--classified",root.resolve("data").toString(),"--gene",gene,"--tumor-type","T");
    }

    private String table(String name) throws IOException {
        return Files.readString(out.resolve(name+".tsv"));
    }

    private void failed(int actual, int expected) throws IOException {
        assertEquals(expected,actual,log.toString());
        String word = expected==3 ? "SKIP3" : "FAIL2";
        assertTrue(log.toString().contains(word));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(word));
        try (var files = Files.list(out)) {
            assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
        }
    }

    @Test void mskKeepsAllMutationsAndUnmatchedSamples() throws IOException {
        assertEquals(0,prepare("msk",0),log.toString());
        assertEquals("sample\ns1\ns2\ns3\n",table("ok_samples"));
        String clinical = table("clinical");
        assertTrue(clinical.contains("SITE.x\tSITE.y"));
        assertTrue(clinical.contains("s2\t0.1\tCRC\tP\t10\tB\tA"));
        assertTrue(clinical.contains("s3\t0.45\tMEL\tM\t45\tD\tNA"));
        assertTrue(clinical.indexOf("s2") < clinical.indexOf("s1"));
        String genomic = table("genomic");
        assertTrue(genomic.contains("s2\tchrX\t4\t6\tA\tT\t1\t3"));
        assertTrue(genomic.contains("none\tchrX"));
        assertTrue(genomic.contains("\tNaN\n"));
        assertTrue(log.toString().contains("no patient match"));
        assertEquals(2,prepare("msk",0));
        assertEquals(genomic,table("genomic"));
    }

    @Test void dfciFiltersBeforeCountingAndUsesStrictPurityThreshold() throws IOException {
        String preamble = "# metadata\n".repeat(4);
        write("samples",preamble + SAMPLES.replace("ONCOTREE_CODE","ONCOTREE_PRIMARY_DIAGNOSIS"));
        write("patients",preamble + PATIENTS);
        write("mutations",tableInput().replace("HGVSp_Short","Amino_Acid_Change"));
        assertEquals(0,prepare("dfci",4),log.toString());
        assertEquals("sample\ns3\n",table("ok_samples"));
        assertFalse(table("genomic").contains("s1\t"));
        assertTrue(table("genomic").contains("s2\t"));
        assertTrue(table("genomic").contains("HGVSp_Short"));
    }

    private String tableInput() throws IOException { return Files.readString(root.resolve("mutations")); }

    @Test void noEligibilityReturnsHeadersAndWarning() throws IOException {
        write("mutations",MUTATIONS + variant("s1","1","2"));
        assertEquals(0,prepare("msk",0));
        assertEquals("sample\n",table("ok_samples"));
        assertTrue(log.toString().contains("No samples met"));
    }

    @Test void duplicatePatientPreventsExpansion() throws IOException {
        write("patients",PATIENTS + "P\tF\n");
        failed(prepare("msk",0),2);
    }

    @Test void lateDuplicateSampleRollsBack() throws IOException {
        write("samples",SAMPLES+"s2\tP\t1\tLUAD\tL\n");
        failed(prepare("msk",0),2);
    }

    @Test void reorderedCoordinatesFail() throws IOException {
        write("mutations",tableInput().replace("\t4\t5\t","\t9\t5\t"));
        failed(prepare("msk",0),2);
    }

    @ParameterizedTest @ValueSource(strings={"-1","1.2","x","Infinity","2147483647"})
    void invalidReadCountsFail(String alt) throws IOException {
        write("mutations",MUTATIONS+variant("s1",alt,"2"));
        failed(prepare("msk",0),2);
    }

    @Test void invalidPurityFails() throws IOException {
        write("samples",SAMPLES.replace("\t10\t","\t101\t"));
        failed(prepare("msk",0),2);
    }

    @Test void rejectMissingPatientKey() throws IOException {
        write("patients",PATIENTS+"NA\tF\n");
        failed(prepare("msk",0),2);
    }

    @Test void missingTableSkips() throws IOException {
        failed(propensity(),3);
    }

    @Test void propensityCountsWithinStrataAndRetainsMissingOutcome() throws IOException {
        var data = new StringBuilder(CLASSIFIED);
        for (int i=0;i<99;i++) data.append("S"+i+"\tLUAD\tG\tKRAS\tBK\tPrimary\t0\tx\n");
        data.append("S0\tLUAD\tG\tKRAS\tBK\tPrimary\t0\tx\n"); // within-stratum duplicate
        data.append("S0\tLUAD\tG\tKRAS\tPMK\tPrimary\tNA\tx\n"); // across strata
        data.append("S0\tLUAD\tG\tKRAS\tPMK\tMetastasis\t1\tx\n");
        write("data",data.toString());
        assertEquals(0,propensity(),log.toString());
        assertTrue(table("propensity").contains("LUAD:mKRAS:wEGFR\tG\t100\t1\tBK\t0\t99\n"));
        assertTrue(table("propensity").contains("\tPMK\tNA\t1\n"));
        assertTrue(log.toString().contains("missing MET_COUNT"));
    }

    @Test void duplicatesAloneCannotQualify() throws IOException {
        write("data",CLASSIFIED + "S1\tX\tG\tNA\tBK\tPrimary\t2\tx\n".repeat(200));
        assertEquals(0,propensity());
        assertEquals(1,table("propensity").lines().count());
        assertTrue(log.toString().contains("No primary group"));
    }

    @Test void survivalUsesStableHighestClassThenFirstWildType() throws IOException {
        write("data",CLASSIFIED+"S2\tT\tG:h\tG\tPWK\tPrimary\t0\tr1\n"
                +"S2\tT\tG:h\tG\tPMK\tPrimary\t0\tr2\n"
                +"S2\tT\tG:h\tG\tPMK\tPrimary\t0\tr3\n"
                +"S1\tT\tOTHER\tOTHER\tBK\tPrimary\t0\tr4\n"
                +"S1\tT\tOTHER\tOTHER\tPMK\tPrimary\t0\tr5\n"
                +"S3\tT\tG2\tG2\tBK\tPrimary\t0\tr6\n");
        assertEquals(0,survival("G:h"),log.toString());
        assertEquals(CLASSIFIED+"S2\tT\tG:h\tG\tPMK\tPrimary\t0\tr2\n"
                +"S1\tT\tG:h\tOTHER\tWT\tPrimary\t0\tr4\n",table("survival"));
    }

    @Test void inconsistentGenotypeWarnsWithoutSilentlyChangingSelection() throws IOException {
        write("data",CLASSIFIED+"S\tT\tG\tNA\tBK\tPrimary\t0\tx\n");
        assertEquals(0,survival("G"));
        assertTrue(log.toString().contains("both groups"));
        assertEquals(3,table("survival").lines().count());
    }

    @Test void unsupportedPatternFails() throws IOException {
        write("data",CLASSIFIED);
        failed(survival("A.*"),2);
    }

    @Test void wrongMutationClassFails() throws IOException {
        write("data",CLASSIFIED+"S\tT\tG\tG\tunknown\tPrimary\t0\tx\n");
        failed(survival("G"),2);
    }

    @Test void unknownOptionFails() {
        assertEquals(2,run("survival","--bad","x"));
        assertFalse(Files.exists(out));
    }
}
