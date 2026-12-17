/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MochaCliTest {
    @TempDir Path dir;
    Path events, times, results;
    final ByteArrayOutputStream log=new ByteArrayOutputStream();
    static final String HEAD="PatientID,Cohort,event,mCA_Detected,cf_pre,cf_post,change_in_days,growth_rate\n";
    static final String DATA="""
            a,Healthy,mCA,Both Timepoints,0.1,0.1,100,0
            a,Healthy,mCA,Both Timepoints,0.1,0.2,100,0.0069314718
            a,Healthy,mCA,Post Treatment Only,0.05,0.2,100,0.0138629436
            b,Carboplatin,mCA,Post Treatment Only,0.1,0.2,100,0.0069314718
            c,Carboplatin,mCA,Both Timepoints,0.1,0.1,100,0
            d,PARPi,mCA,Pre Treatment Only,0.2,0.1,100,-0.0069314718
            e,PARPi,mCA,Both Timepoints,0.02,0.08,100,0.0138629436
            f,Healthy,mLOY,Both Timepoints,0.04,0.1,100,0.009
            g,Healthy,mCA,Post-Post Treatment Only,0.04,0.1,100,0.009
            """;
    @BeforeEach void inputs() throws IOException {
        events=dir.resolve("events.csv");times=dir.resolve("timepoints.csv");results=dir.resolve("out");
        Files.writeString(events,"chrom,type\nchrX,Loss\nchr1,Gain\nchr1,Gain\nchr2,CN-LOH\nchr3,Missing\nchr4,\n");
        Files.writeString(times,HEAD+DATA);
    }
    private int run(String... args) {
        var stream=new PrintStream(log);
        return MochaCli.run(args,stream,stream);
    }
    private int serial() { return run("serial","--calls",events.toString(),"--timepoints",times.toString(),"--out",results.toString()); }
    private String text(String f) throws IOException { return Files.readString(results.resolve(f)); }
    private void invalid() throws IOException {
        assertEquals(2,serial());
        assertTrue(text("WARNINGS.md").contains("FAIL2"));
        assertFalse(Files.exists(results.resolve("copy-change.tsv")));
    }
    @Test void denominatorBeforeExclusion() throws IOException {
        assertEquals(0,serial(),log::toString);
        assertTrue(text("copy-change.tsv").contains("1\tgain\t2\t-0.5"));
        assertTrue(text("copy-change.tsv").contains("2\tneutral\t1\t-0.25"));
    }
    @Test void distinctWithinDetectionOnly() throws IOException {
        assertEquals(0,serial());
        assertTrue(text("detection.tsv").contains("Healthy\tBoth Timepoints\t1\t2\t0.5"));
        assertTrue(text("WARNINGS.md").contains("patient-category"));
        assertEquals(8,text("growth.tsv").lines().count());
    }
    @Test void pooledMeansAndRefit() throws IOException {
        assertEquals(0,serial());
        var rows=Files.readAllLines(results.resolve("contrasts.tsv"));
        assertEquals(4,rows.size());
        assertTrue(rows.get(1).startsWith("Healthy\tCarboplatin\t3\t2\t4\t"));
        assertEquals(-0.0034657359,Double.parseDouble(rows.get(1).split("\t")[5]),1e-12);
        assertTrue(rows.get(3).startsWith("Carboplatin\tPARPi\t2\t2\t2\t"));
        assertEquals(1.0,Double.parseDouble(rows.get(3).split("\t")[7]),1e-12);
    }
    @Test void missingRateKeepsDetection() throws IOException {
        Files.writeString(times,HEAD+DATA.replace(",0.0069314718",",Inf"));
        assertEquals(0,serial());
        assertTrue(text("WARNINGS.md").contains("2 missing"));
        assertTrue(text("detection.tsv").contains("Carboplatin\tPost Treatment Only\t1\t2\t0.5"));
    }
    @Test void disagreementRetainsReportedRate() throws IOException {
        Files.writeString(times,HEAD+DATA.replace(",0.0069314718",",0.07"));
        assertEquals(0,serial());
        assertTrue(text("WARNINGS.md").contains("2 rates differ"));
        assertTrue(text("growth.tsv").contains("\t0.07\t"));
    }
    @Test void zeroFraction() throws IOException { Files.writeString(times,HEAD+DATA.replaceFirst("0.1,","0,"));invalid(); }
    @Test void invalidDays() throws IOException { Files.writeString(times,HEAD+DATA.replaceFirst("100,","-1,"));invalid(); }
    @Test void badCohort() throws IOException { Files.writeString(times,HEAD+DATA.replaceFirst("PARPi","Other"));invalid(); }
    @Test void missingColumn() throws IOException { Files.writeString(times,HEAD.replace("cf_pre","before")+DATA);invalid(); }
    @Test void missingInput() throws IOException {
        Files.delete(events);assertEquals(3,serial());assertTrue(text("WARNINGS.md").contains("SKIP3"));
    }
    @Test void missingTool() throws IOException {
        assertEquals(3,run("call","--bcftools",dir.resolve("missing").toString(),"--input",events.toString(),
                "--genome","GRCh38","--out",results.toString()));
        assertTrue(text("WARNINGS.md").contains("bcftools"));
    }
    @Test void existingOutput() throws IOException {
        Files.createDirectory(results);Files.writeString(results.resolve("protected"),"keep");
        assertEquals(2,serial());assertEquals("keep",text("protected"));
    }
}
