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

class DirectNetCliTest {
    @TempDir Path tmp;
    static final String G = "response\tpredictor\tgain\n";
    static final String P = "ExperimentCellType\tpred_uid\talpha\tprecision\trecall\n";
    static final String M = "A\tDIRECTNET.Importance\t";
    static final String C = P+M+"Inf\tNA\t0\n"+M+"0.9\t0.8\t0.3\n"+M+"0.2\t0.4\t0.7\n"+M+"0\t0.1\t1\n";
    static final String L = "cell\tcluster\td1\na\tC\t0\nb\tD\t1\n";
    static final String X = "cell\ty\tx\nb\t1\t2\na\t2\t1\n";
    static final String Q = "response\tpredictor\ny\tx\n";

    private Path run(int code,String op,String data,String... options) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"case");
        Path input = dir.resolve("input.tsv"), out = dir.resolve("result");
        if (data!=null) Files.writeString(input,data);
        var args = new ArrayList<>(List.of(op,"--input",input.toString(),"--out",out.toString()));
        for (int i=0;i<options.length;i+=2) {
            args.add("--"+options[i]);
            args.add(Set.of("pairs","counts").contains(options[i]) ? Files.writeString(dir.resolve(options[i]+".tsv"),options[i+1]).toString() : options[i+1]);
        }
        var log = new ByteArrayOutputStream();
        var ps = new PrintStream(log);
        assertEquals(code,DirectNetCli.run(args.toArray(String[]::new),ps,ps),log::toString);
        if (code!=0) {
            assertTrue(log.toString().contains(code==3 ? "SKIP3" : "FAIL2"));
            try (var stream = Files.list(out)) { assertEquals(3,stream.count()); }
        }
        return out;
    }

    @Test void medianAndLowerThresholdAreStrict() throws IOException {
        Path d = run(0,"classify",G+"a\tu\t0.001\na\tv\t0.2\na\tw\t0.799\n");
        assertEquals(List.of("response\tpredictor\tgain\tfunction_type","a\tu\t0.001\tLC",
                "a\tv\t0.2\tMC","a\tw\t0.799\tHC"),Files.readAllLines(d.resolve("importance.tsv")));
    }
    @Test void pooledCutoff() throws IOException {
        Path d = run(0,"classify",G+"r\tp\t1\ns\tp\t.25\ns\tq\t.75\n");
        String x = Files.readString(d.resolve("importance.tsv"));
        assertTrue(x.contains("r\tp\t1.0\tHC"));
        assertTrue(x.contains("s\tq\t0.75\tMC"));
    }
    @Test void leftRectangleAndNoTerminalSegment() throws IOException {
        Path d = run(0,"benchmark",C);
        String[] r = Files.readAllLines(d.resolve("benchmark.tsv")).get(1).split("\t");
        assertEquals("4",r[1]);
        assertEquals(.48,Double.parseDouble(r[2]),1e-14);
        assertEquals("0.7",r[3]);
        assertEquals("0.4",r[4]);
        assertEquals("0.2",r[5]);
    }
    @Test void insufficientRecall() throws IOException {
        Path d = run(0,"benchmark",C.replace("\t0.7\n","\t0.69\n"));
        assertTrue(Files.readString(d.resolve("benchmark.tsv")).endsWith("\tNA\tNA\n"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("70%"));
    }
    @Test void missing() throws IOException { run(3,"classify",null); }
    @Test void missingRunner() throws IOException {
        run(3,"fit",L,"counts",X,"pairs",Q,"overlap","accepted","rscript",tmp.resolve("absent").toString());
    }
    @Test void invalidOverlap() throws IOException { run(2,"fit",L,"counts",X,"pairs",Q,"overlap","prefer"); }
    @Test void duplicateLayout() throws IOException { run(2,"fit",L+"a\tC\t0\n","counts",X,"pairs",Q,"overlap","notebook"); }
    @Test void negativeCount() throws IOException { run(2,"fit",L,"counts",X.replace("2","-2"),"pairs",Q,"overlap","accepted"); }
    @Test void unmatchedCells() throws IOException { run(2,"fit",L,"counts",X.replace("a\t","z\t"),"pairs",Q,"overlap","notebook"); }
    @Test void duplicatePair() throws IOException { run(2,"fit",L,"counts",X,"pairs",Q+"y\tx\n","overlap","accepted"); }
    @Test void alias() throws IOException { run(2,"fit",L,"counts",X,"pairs",Q+"x\ty\n","overlap","notebook"); }
    @Test void nonmatchingPair() throws IOException { run(2,"fit",L,"counts",X,"pairs",Q+"x\tz\n","overlap","notebook"); }
    @Test void repeatedGain() throws IOException { run(2,"classify",G+"a\tx\t0.5\na\tx\t0.5\n"); }
    @Test void noGains() throws IOException { run(2,"classify",G); }
    @Test void mixedCurves() throws IOException { run(2,"benchmark",C.replace("A\tDIRECTNET.Importance\t0.2","B\tDIRECTNET.Importance\t0.2")); }
    @Test void unorderedCurve() throws IOException { run(2,"benchmark",C.replace("0.2","0.95")); }
    @Test void incompleteCurve() throws IOException { run(2,"benchmark",C.replace("\t1\n","\t0.99\n")); }
    @Test void decreasingRecall() throws IOException { run(2,"benchmark",C.replace("\t0.7\n","\t0.1\n")); }
    @ParameterizedTest @ValueSource(strings={"0","-1","NA","0.1","NaN","Infinity","1.1",""})
    void badGain(String s) throws IOException { run(2,"classify",G+"r\tp\t"+s+"\n"); }
}
