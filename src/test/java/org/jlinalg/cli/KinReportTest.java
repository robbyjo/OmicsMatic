/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class KinReportTest {
    @TempDir Path dir;
    private int command(String... args) {
        try (var log=new PrintStream(OutputStream.nullOutputStream())) {
            var full=new ArrayList<String>(List.of("kin"));full.addAll(List.of(args));
            return JLinAlgCli.run(full.toArray(String[]::new),log,log);
        }
    }
    private Path put(Path root,String rel,String value) throws IOException {
        Path dest=root.resolve(rel);Files.createDirectories(dest.getParent());return Files.writeString(dest,value);
    }
    private Path fixture(String likelihood,String winner,String gamma,String path) throws IOException {
        Path in=dir.resolve("in");
        put(in,"likfiles/A_._B.csv",likelihood);
        put(in,"gammafiles/pw_A_._B/rel_"+winner+".csv",gamma);
        put(in,"resfiles/pw_A_._B/rel_"+winner+".csv",path);
        put(dir,"targets","A\nB\n");
        return in;
    }
    private int summarize(Path in,Path out) {
        return command("summarize","--input",in.toString(),"--targets",dir.resolve("targets").toString(),"--out",out.toString());
    }

    @Test void ranksAgainstOutsideDegreeAndCountsContiguousStateRuns() throws Exception {
        Path in=fixture("1,4,5,3,7,6,2,9,10,0","pc",
                "0,1,0\n1,0,0\n1,0,0\n0,0,1\n","0.75\n1\n0.75\n0.75\n");
        Path out=dir.resolve("result");
        assertEquals(0,summarize(in,out));
        String[] row=Files.readAllLines(out.resolve("KIN_results.csv")).get(1).split("\t",-1);
        assertArrayEquals(new String[]{"0","A_._B","Parent-Child","Second Degree","3.0","Siblings","1.0","0.25","0.5","0.25","3","2"}, row);
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
        assertEquals(2,summarize(in,out));
    }

    @Test void firstDegreeOnlyRetainsUnroundedWithinDegreeLikelihood() throws Exception {
        Path in=fixture("1,4,5,3,7,6,2,8.8765432109877,10,0","pc",
                "0.25,0.5,0.25\n0.25,0.5,0.25\n","1\n0.75\n");
        Path out=dir.resolve("precision");
        assertEquals(0,summarize(in,out));
        String value=Files.readAllLines(out.resolve("KIN_results.csv")).get(1).split("\t",-1)[6];
        assertEquals(1.1234567890123,Double.parseDouble(value),1e-13);
    }

    @Test void noInformativeModelsRetainSourceSentinelAndEmptyIbdCount() throws Exception {
        Path in=fixture(String.join("\n",Collections.nCopies(10,"-inf")),"un","-9,-9,-9\n-9,-9,-9\n","-9\n-9\n");
        Path out=dir.resolve("without-evidence");assertEquals(0,summarize(in,out));
        String[] row=Files.readAllLines(out.resolve("KIN_results.csv")).get(1).split("\t",-1);
        assertEquals("",row[4]);assertEquals("0.333",row[7]);assertEquals("0",row[10]);assertEquals("1",row[11]);
        String diag=Files.readString(out.resolve("pair-diagnostics.tsv"));
        assertTrue(diag.contains("source-minus-nine-sentinel"));assertTrue(diag.contains("no-finite-model-likelihood"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no supported relationship call"));
    }

    @Test void missingWinningPathAndMalformedPosteriorDoNotPublishReports() throws Exception {
        Path in=fixture("10,9,8,7,6,5,4,3,2,1","un","0.2,0.5,0.3\n0.2,0.5,0.3\n","1\n1\n");
        Path res=in.resolve("resfiles/pw_A_._B/rel_un.csv");Files.delete(res);
        Path skipped=dir.resolve("skip");assertEquals(3,summarize(in,skipped));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("resfiles"));
        Files.writeString(res,"1\n");
        Path failed=dir.resolve("fail");assertEquals(2,summarize(in,failed));
        assertFalse(Files.exists(failed.resolve("KIN_results.csv")));
    }

    @Test void joinsPairOrientationsAndKeepsUnmatchedRowsAndMissingClass() throws Exception {
        Path a=put(dir,"a.tsv","Pair\tRelatedness\tk0\nA_._B\tSiblings\t0.125\nA_._C\tUnrelated\t0.7\nB_._C\tThird Degree\t0.2\n");
        Path b=put(dir,"b.tsv","Pair\tRelatedness\tk0\nB_._A\tFirst Degree\t0.25\nC_._A\t–\t\nX_._Y\tUnrelated\t1\n");
        Path out=dir.resolve("compared");
        assertEquals(0,command("compare","--expected",a.toString(),"--observed",b.toString(),"--out",out.toString()));
        var lines=Files.readAllLines(out.resolve("pairs.tsv"));
        assertEquals(5,lines.size());
        assertTrue(lines.get(1).endsWith("false\tfirst\tfirst\ttrue"));assertTrue(lines.get(3).contains("expected-only"));assertTrue(lines.get(4).contains("observed-only"));
        assertTrue(Files.readString(out.resolve("field-differences.tsv")).contains("k0\t0.125\t0.25\t0.125"));
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("both_relationships_available: 1"));
    }

    @Test void refusesToMergeAmbiguousRepeatedPairsAndSupportsQuotedCsv() throws Exception {
        Path a=put(dir,"a.csv","Pair,Relatedness,k1\n\"A,A_._B\",Unrelated,0.20\n");
        Path b=put(dir,"b.tsv","ID1\tID2\tRelatedness\tk1\nB\tA,A\tUnrelated\t0.2\n");
        Path out=dir.resolve("clean");assertEquals(0,command("compare","--expected",a.toString(),"--observed",b.toString(),"--out",out.toString()));
        assertEquals(1,Files.readAllLines(out.resolve("field-differences.tsv")).size());
        Files.writeString(b,"A,A\tB\tUnrelated\t0.2\n",StandardOpenOption.APPEND);
        Path bad=dir.resolve("bad");assertEquals(2,command("compare","--expected",a.toString(),"--observed",b.toString(),"--out",bad.toString()));
        assertFalse(Files.exists(bad.resolve("pairs.tsv")));assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("duplicate pair"));
    }
}
