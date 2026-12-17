/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class GencallCliTest {
    @TempDir Path dir;
    static final String HEADER="Name\tChr\tPosition\tintensity_only\tA.X\tA.Y\tB.X\tB.Y\n";
    static final String INPUT=HEADER+"p1\t1\t10\t0\t1\t0\t0.5\t0.5\n";
    static final String FIELDS="marker\tgentrain_score\tintensity_threshold\taa_n\taa_theta_mean\taa_theta_dev\taa_r_mean\taa_r_dev"+
            "\tab_n\tab_theta_mean\tab_theta_dev\tab_r_mean\tab_r_dev\tbb_n\tbb_theta_mean\tbb_theta_dev\tbb_r_mean\tbb_r_dev\n";
    static final String PARAMS="p1\t0.91\t0.1\t26\t0.05\t0.06\t1\t0.15\t30\t0.5\t0.03\t1\t0.15\t24\t0.95\t0.05\t1\t0.14\n";
    private Path run(int expected,String input,String clusters,String... more) throws IOException {
        Path f=dir.resolve("intensities"),m=dir.resolve("model"),dest=dir.resolve("out");
        if (input!=null) Files.writeString(f,input);
        if (clusters!=null) Files.writeString(m,clusters);
        var args=new ArrayList<>(List.of("call","--input",f.toString(),"--clusters",m.toString(),"--out",dest.toString()));
        args.addAll(List.of(more));
        var b=new ByteArrayOutputStream();
        try (var stream=new PrintStream(b)) {
            assertEquals(expected,GencallCli.run(args.toArray(String[]::new),stream,stream),b::toString);
        }
        if (expected!=0) {
            assertTrue(b.toString().contains(expected==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(dest.resolve("calls.tsv")));
            assertFalse(Files.exists(dest.resolve("zcall.tsv")));
        }
        return dest;
    }
    @Test void diploidHandoff() throws IOException {
        var out=run(0,INPUT+"x\tX\t4\t1\t3\t1\t4\t2\n",FIELDS+PARAMS);
        assertEquals(List.of("p1"),Files.readAllLines(out.resolve("assay.txt")));
        assertEquals(List.of("A","B"),Files.readAllLines(out.resolve("roster.txt")));
        try (var z=new ZcallReport(out.resolve("zcall.tsv"))) {
            assertTrue(z.next());
            assertEquals("AA",z.genotype(0));
            assertEquals("AB",z.genotype(1));
            assertEquals(.5,z.y(1));
            assertFalse(z.next());
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("intensity-only"));
    }
    @Test void equalScorePasses() throws IOException {
        var model=GencallCli.readModels(Files.writeString(dir.resolve("m"),FIELDS+PARAMS)).get("p1");
        var initial=GencallCli.call(model,0,1,.15f);
        assertEquals(2,initial.genotype());
        assertEquals(2,GencallCli.call(model,0,1,initial.score()).genotype());
        assertEquals(3,GencallCli.call(model,0,1,Math.nextUp(initial.score())).genotype());
        assertEquals("low_intensity",GencallCli.call(model,.05f,0,.15f).reason());
        assertEquals("zero_signal",GencallCli.call(model,0,0,.15f).reason());
    }
    @Test void missingScoreIsNotCalled() throws IOException {
        var out=run(0,INPUT,FIELDS+PARAMS.replace("0.91","NaN"));
        assertTrue(Files.readString(out.resolve("calls.tsv")).contains("missing_training_score"));
        assertTrue(Files.readString(out.resolve("samples.tsv")).contains("A\t1\t0\t0.0\ttrue"));
    }
    @Test void exactStudyCutoff() throws IOException {
        var input=new StringBuilder(HEADER);
        var model=new StringBuilder(FIELDS);
        for (int i=0;i<50;i++) {
            input.append("p").append(i).append("\t1\t").append(i+1).append("\t0\t")
                    .append(i<1?0:1).append("\t0\t0\t").append(i<2?0:1).append('\n');
            model.append(PARAMS.replace("p1","p"+i));
        }
        Path out=run(0,input.toString(),model.toString());
        assertEquals(List.of("A\t50\t49\t0.98\tfalse","B\t50\t48\t0.96\ttrue"),
                Files.readAllLines(out.resolve("samples.tsv")).subList(1,3));
    }

    @Test void missingModel() throws IOException {run(3,INPUT,null);}
    @Test void missingInput() throws IOException {run(3,null,FIELDS+PARAMS);}
    @Test void duplicateModel() throws IOException {run(2,INPUT,FIELDS+PARAMS+PARAMS);}
    @Test void mismatchedProbe() throws IOException {run(2,INPUT,FIELDS+PARAMS.replace("p1","p2"));}
    @Test void duplicateProbe() throws IOException {run(2,INPUT+INPUT.substring(HEADER.length()),FIELDS+PARAMS);}
    @Test void duplicateSample() throws IOException {run(2,INPUT.replace("B.","A."),FIELDS+PARAMS);}
    @Test void wrongOrder() throws IOException {run(2,INPUT.replace("A.Y","B.Y"),FIELDS+PARAMS);}
    @Test void onlyControl() throws IOException {run(2,INPUT.replace("10\t0","10\t1"),FIELDS+PARAMS);}
    @Test void zeroCounts() throws IOException {
        var out=run(0,INPUT,FIELDS+PARAMS.replace("\t26\t","\t0\t").replace("\t30\t","\t0\t").replace("\t24\t","\t0\t"));
        assertTrue(Files.readString(out.resolve("calls.tsv")).contains("untrained"));
    }
    @ParameterizedTest @ValueSource(strings={"0","-1","1.1","NaN","Infinity"})
    void invalidCutoff(String value) throws IOException {run(2,INPUT,FIELDS+PARAMS,"--cutoff",value);}
    @ParameterizedTest @ValueSource(strings={"-1","NaN","Infinity","","foo","1e77"})
    void invalidIntensity(String x) throws IOException {
        run(2,INPUT.replace("0.5\t0.5",x+"\t0.5"),FIELDS+PARAMS);
    }
}
