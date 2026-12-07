/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TracerCliTest {
    @TempDir Path temp;

    private Path input(String name, String data) throws IOException {
        return Files.writeString(temp.resolve(name), data);
    }
    private int run(String... args) {
        try (var silence = new PrintStream(OutputStream.nullOutputStream())) {
            return TracerCli.run(args,silence,silence);
        }
    }
    private static Map<String,String> row(Path path,int index) throws IOException {
        List<String> data=Files.readAllLines(path);
        String[] fields=data.get(0).split("\t"), values=data.get(index).split("\t",-1);
        Map<String,String> result=new LinkedHashMap<>();
        for(int i=0;i<fields.length;i++) result.put(fields[i],values[i]);
        return result;
    }

    @Test void readsOriginalBurnInStatesAndRetainedCategoryCodesFromGzip() throws Exception {
        Path f=temp.resolve("values.log.gz");
        try(var out=new GZIPOutputStream(Files.newOutputStream(f))) {
            out.write(("# a core example\nstate\tchoice\tx\t\n0\tB\t1\t\n10\tA\t2\t\n"+
                    "20\tB\t2.0\t\n30\tC\t7\t\n40\tB\t9\t\n").getBytes());
        }
        TracerChain a=TracerChain.read(f,19L);
        assertArrayEquals(new long[]{10,20,30,40},a.sampleStates());
        assertEquals(TracerChain.Type.REAL,a.type("x"));
        assertEquals(List.of("B","A","C"),a.categoryLabels("choice"));
        assertArrayEquals(new double[]{1,0,2,0},a.values("choice"));
        assertEquals(4,TracerChain.read(f,null).burninStates);
    }

    @Test void sourceQuantilesHpdTiesAndPositivePairCutoff() throws Exception {
        Path f=input("posterior.log","state\tx\n0\t2.0\n10\t4.0\n20\t6.0\n30\t8.0\n40\t10.0\n");
        Path out=temp.resolve("summaries");
        assertEquals(0,run("summarize","--log",f.toString(),"--ess-threshold","5","--out",out.toString()));
        Map<String,String> r=row(out.resolve("summary.tsv"),1);
        assertEquals(6,Double.parseDouble(r.get("mean")));
        assertEquals(10,Double.parseDouble(r.get("variance")));
        assertEquals(6,Double.parseDouble(r.get("median")));
        assertEquals("2.0",r.get("hpd50_low")); // round(0.5*5)=3, first tied width
        assertEquals("6.0",r.get("hpd50_high"));
        // gamma_0=8; gamma_1=4 and gamma_2=-4/3; the first pair contributes to the estimate.
        assertEquals(50.0/3,Double.parseDouble(r.get("act")),1e-12);
        assertEquals(3,Double.parseDouble(r.get("ess")),1e-12);
        assertEquals("false",row(out.resolve("ess-check.tsv"),1).get("strictly_greater"));
    }

    @Test void categoriesUseEncounterOrderAndPriorNumericTextIsReencoded() throws Exception {
        Path f=input("cat.log","state\ttrait\tclass\n0\t1\tB\n1\t2\tA\n2\tA\tB\n3\t1\tA\n4\tA\tC\n");
        var c=TracerChain.read(f,null);
        assertEquals(List.of("1.0","2.0","A","1"),c.categoryLabels("trait"));
        Path out=temp.resolve("summary");
        assertEquals(0,run("summarize","--log",f.toString(),"--out",out.toString()));
        var s=row(out.resolve("summary.tsv"),2);
        assertEquals("B",s.get("mode")); // two equal-frequency categories, B was encoded first
        assertEquals("NA",s.get("ess"));
        assertTrue(Files.readString(out.resolve("frequencies.tsv")).contains("chain1\tclass\tB\t2\t0.4\ttrue"));
    }

    @Test void constantAndNonfiniteParametersRemainVisibleWithUndefinedDiagnostics() throws Exception {
        Path f=input("flat.log","state\tflat\tbad\tgood\n0\t9\tNaN\t1\n2\t9\t2\t2\n4\t9\t3\t3\n");
        Path out=temp.resolve("out");
        assertEquals(0,run("summarize","--log",f.toString(),"--out",out.toString()));
        var flat=row(out.resolve("summary.tsv"),1);
        assertEquals("constant",flat.get("status"));
        assertEquals("9.0",flat.get("mean"));
        assertEquals("NA",flat.get("hpd_low"));
        assertEquals("nonfinite-input",row(out.resolve("summary.tsv"),2).get("status"));
        assertEquals("2.0",row(out.resolve("summary.tsv"),3).get("mean"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("nonfinite"));
    }

    @Test void combinesNumericChainsAndPreservesConflictingCategoryLabelsPerChain() throws Exception {
        input("one.log","state\tx\tstate.label\n0\t1\tA\n10\t2\tB\n20\t3\tA\n");
        input("two.log","state\tx\tstate.label\n0\t9\tB\n10\t6\tA\n20\t3\tB\n");
        Path files=input("chain-paths","one.log\ntwo.log\n");
        Path out=temp.resolve("both");
        assertEquals(0,run("summarize","--logs",files.toString(),"--out",out.toString()));
        Map<String,String> combined=row(out.resolve("summary.tsv"),5);
        assertEquals("combined",combined.get("chain"));
        assertEquals("4.0",combined.get("mean"));
        assertEquals(6,Files.readAllLines(out.resolve("summary.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("codebooks differ"));
        Files.copy(temp.resolve("one.log"),temp.resolve("separate-copy.log"));
        Path duplicateList=input("copied-files","one.log\nseparate-copy.log\n");
        Path duplicateOut=temp.resolve("copied-chains");
        assertEquals(0,run("summarize","--logs",duplicateList.toString(),"--out",duplicateOut.toString()));
        assertTrue(Files.readString(duplicateOut.resolve("WARNINGS.md")).contains("byte-identical"));
        assertEquals("6",row(duplicateOut.resolve("summary.tsv"),5).get("n"));
    }

    @Test void wrongStepMalformedRowsOverburnAndReusedDestinationsAreActionable() throws Exception {
        Path a=input("a.log","state\tx\n0\t1\n10\t2\n20\t3\n");
        input("b.log","state\tx\n0\t1\n1\t2\n2\t3\n");
        Path list=input("list","a.log\nb.log\n");
        Path out=temp.resolve("fail");
        assertEquals(2,run("summarize","--logs",list.toString(),"--combine","true","--out",out.toString()));
        assertFalse(Files.exists(out.resolve("summary.tsv")));
        Path marker=Files.writeString(out.resolve("untouched"),"keep");
        assertEquals(2,run("summarize","--log",a.toString(),"--out",out.toString()));
        assertEquals("keep",Files.readString(marker));
        assertEquals(0,run("summarize","--logs",list.toString(),"--out",temp.resolve("separate").toString()));
        assertThrows(IOException.class,()->TracerChain.read(a,30L));
        Path bad=input("bad.log","state\tx\n0\t1\n1\t\n2\t2\n");
        assertThrows(IOException.class,()->TracerChain.read(bad,null));
        Path gaps=input("gap.log","state\tx\n0\t1\n1\t2\n2\t3\n5\t5\n");
        assertThrows(IOException.class,()->TracerChain.read(gaps,null));
        assertEquals(3,run("summarize","--log",temp.resolve("none").toString(),"--out",temp.resolve("skip").toString()));
    }
}
