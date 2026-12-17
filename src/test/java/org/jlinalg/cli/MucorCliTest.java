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

final class MucorCliTest {
    @TempDir Path root;
    private static final String ROSTER="sample\nB\nA\nC\nD\n";
    private static final String HEADER="chr\tpos\tref\talt\tvf\tdp\tfeature\tsample\tsource\n";
    private static final String DATA=HEADER+"1\t20\tA\tG\t0.2\t20\tF\tA\tone\n"+
            "1\t20\tA\tG\t0.4\t60\tF\tA\ttwo\n1\t20\tA\tG\t0.1\t40\tF\tB\tone\n"+
            "1\t20\tAT\tG\t0.3\t40\tOther\tC\tone\n2\t20\tA\tG\t0.5\t40\tF\tC\tone\n";
    private Path run(int status,String calls,String roster,String profile) throws Exception {
        Path out=root.resolve("result");
        Path input=root.resolve("calls.tsv");
        if (calls!=null) Files.writeString(input,calls);
        Path samples=Files.writeString(root.resolve("roster.tsv"),roster);
        var buffer=new ByteArrayOutputStream();
        try (var log=new PrintStream(buffer,true,StandardCharsets.UTF_8)) {
            int result=MucorCli.run(new String[]{"aggregate","--input",input.toString(),
                    "--samples",samples.toString(),"--profile",profile,"--out",out.toString()},log,log);
            assertEquals(status,result,buffer.toString(StandardCharsets.UTF_8));
        }
        if (status!=0) {
            String marker=status==2?"FAIL2":"SKIP3";
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertTrue(buffer.toString(StandardCharsets.UTF_8).contains(marker));
            assertFalse(Files.exists(out.resolve("counts.tsv")));
            assertFalse(Files.exists(out.resolve("excluded.tsv")));
        }
        return out;
    }

    @Test void featureTotalsCountRowsAndDistinctNumericPositions() throws Exception {
        Path out=run(0,DATA,ROSTER,"prepared");
        String[] row=Files.readAllLines(out.resolve("counts.tsv")).get(1).split("\t");
        assertEquals("F",row[0]);
        assertEquals("4",row[1]);
        assertEquals(1.2,Double.parseDouble(row[2]),1e-12);
        assertEquals(.3,Double.parseDouble(row[3]),1e-12);
        assertEquals("1",row[4]);
        assertEquals("3",row[5]);
        assertEquals(List.of("feature\tA\tB\tC","F\t2\t1\t1","Other\t0\t0\t1"),
                Files.readAllLines(out.resolve("feature_by_sample.tsv")));
    }

    @Test void fractionCountsDistinctSamplesAcrossFeatureAndRef() throws Exception {
        Path out=run(0,DATA,ROSTER,"prepared");
        var details=Files.readAllLines(out.resolve("variant_details.tsv"));
        assertEquals(4,details.size());
        assertTrue(details.get(1).endsWith("\t3\t0.75\tA, A, B\tone, two, one"));
        assertTrue(details.get(2).endsWith("\t1\t0.25\tC\tone"));
        assertTrue(details.get(3).endsWith("\t3\t0.75\tC\tone"));
        String warning=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("Multiple reference"));
        assertTrue(warning.contains("repeated"));
        assertTrue(warning.contains("denominator"));
    }

    @Test void mutationMatricesAndDepthWeightedFraction() throws Exception {
        Path out=run(0,DATA,ROSTER,"prepared");
        var lines=Files.readAllLines(out.resolve("feature_and_mutation_by_sample.tsv"));
        assertEquals("F\t1\t20\tA\tG\t2\t1\t0",lines.get(1));
        var weighted=Files.readAllLines(out.resolve("feature_and_mutation_by_sample_vaf.tsv")).get(1).split("\t");
        assertEquals(.35,Double.parseDouble(weighted[5]),1e-12);
        assertEquals(.1,Double.parseDouble(weighted[6]),1e-12);
        assertEquals(0,Double.parseDouble(weighted[7]));
    }

    @Test void inclusiveTargetedCutoffsAndExclusionReasons() throws Exception {
        String input=HEADER+"1\t1\tA\tC\t.02\t15\t\tA\tx\n1\t2\tG\tA\t.0199\t15\tF\tA\tx\n"+
                "1\t3\tC\tT\t.50\t14\tF\tA\tx\n1\t4\tT\tC\t.01\t10\tF\tB\tx\n";
        Path out=run(0,input,ROSTER,"r006");
        assertEquals(List.of("record\tbelow_vf\tbelow_dp","2\ttrue\tfalse","3\tfalse\ttrue","4\ttrue\ttrue"),
                Files.readAllLines(out.resolve("excluded.tsv")));
        assertTrue(Files.readString(out.resolve("counts.tsv")).contains("NO_FEATURE\t1\t"));
    }

    @Test void multipleAnnotationsInEncounterOrder() throws Exception {
        String prefix="1\t1\tA\tC\t.05\t9\tF\tA\tx\t";
        String data=HEADER.strip()+"\teffect\tfc\n"+prefix+"b\t?\n"+prefix+"a\tannotated\n"+prefix+"b\t\n";
        Path out=run(0,data,ROSTER,"prepared");
        assertTrue(Files.readString(out.resolve("variant_details.tsv")).contains("\tb/a\tannotated\t"));
    }

    @Test void noEligibleRows() throws Exception {
        run(2,HEADER+"1\t1\tA\tC\t.01\t100\tF\tA\tx\n",ROSTER,"r006");
    }
    @Test void headerOnly() throws Exception { run(2,HEADER,ROSTER,"prepared"); }
    @Test void missingPrerequisite() throws Exception { run(3,null,ROSTER,"prepared"); }
    @Test void unknownProfile() throws Exception { run(2,DATA,ROSTER,"other"); }
    @Test void missingMandatoryColumn() throws Exception { run(2,DATA.replace("vf","vaf"),ROSTER,"prepared"); }

    @ParameterizedTest @ValueSource(strings={"sample\n","sample\nA\nA\n","sample\nA\nB\n","sample\nA\nB\nC\nref\n"})
    void badRoster(String roster) throws Exception { run(2,DATA,roster,"prepared"); }

    @ParameterizedTest @ValueSource(strings={"1\t0\tA\tC\t.02\t15", "1\t2\tC\tC\t.02\t15",
            "1\t2\tA\tC,G\t.02\t15", "1\t2\tA\t.\t.02\t15","1\t2\tA\tC\t.02\t0",
            "1\t2\tA\tC\t1.01\t10", "1\t2\tA\tC\t-.1\t10", "1\t2\tA\tC\tNaN\t10",
            "1\t2\tA\tC\tInfinity\t10", "1\t2\tA\tC\t.02\t3.4", "1\t2\tA\tC\t.02"})
    void badCallsAreRejectedBeforeFiltering(String row) throws Exception {
        run(2,DATA+row+"\tF\tA\tx\n",ROSTER,"r006");
    }
}
