/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class H2geneCliTest {
    @TempDir Path tmp;
    private static final String LD = "variant\tb\ta\nb\t1\t-0.5\na\t-0.5\t1\n";
    private static final String DRAWS = "draw\tb\ta\n1\t0.2\t0.1\n2\t0\t0.2\n";
    private Path run(int code,String ld,String draws,String flank) throws Exception {
        Path out = tmp.resolve("out");
        var args = new ArrayList<>(List.of("partition","--out",out.toString(),"--flank",flank));
        for (var e : Map.of("variants","variant\tposition\na\t1\nb\t10001\n",
                "genes","gene\tstart\tend\nA\t1\t1\nB\t23000\t23001\n","ld",ld,"draws",draws).entrySet()) {
            Path f = tmp.resolve(e.getKey());
            if (!e.getValue().equals("missing")) Files.writeString(f,e.getValue());
            args.add("--"+e.getKey());
            args.add(f.toString());
        }
        var log = new ByteArrayOutputStream();
        int returned = H2geneCli.run(args.toArray(String[]::new),System.out,new PrintStream(log));
        assertEquals(code,returned,log.toString());
        if (code!=0) {
            assertTrue(log.toString().contains(code==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(out.resolve("samples.tsv")));
        }
        return out;
    }
    @Test void alignedSignsOverlapAndSampleSd() throws Exception {
        Path out = run(0,LD,DRAWS,"10000");
        var r = Files.readAllLines(out.resolve("genes.tsv"));
        String[] a = r.get(1).split("\t");
        assertEquals("2",a[1]);
        assertEquals(.035,Double.parseDouble(a[2]),1e-14);
        assertEquals(.01/Math.sqrt(2),Double.parseDouble(a[3]),1e-14);
        assertEquals(1.5,Double.parseDouble(a[4]));
        assertTrue(r.get(2).endsWith("\t0\t0.0\t0.0\t0.0"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("empty"));
    }
    @Test void suppliedInterval() throws Exception {
        String row = Files.readAllLines(run(0,LD,DRAWS,"0").resolve("genes.tsv")).get(1);
        assertEquals(.025,Double.parseDouble(row.split("\t")[2]),1e-14);
    }
    @Test void missingLd() throws Exception { run(3,"missing",DRAWS,"0"); }
    @Test void rejectsAsymmetry() throws Exception { run(2,LD.replaceFirst("-0.5","0.5"),DRAWS,"0"); }
    @Test void requiresDrawIds() throws Exception { run(2,LD,DRAWS.replace("\n2","\n1"),"0"); }
    @Test void rejectsWrongLabels() throws Exception { run(2,LD,DRAWS.replace("\tb","\tc"),"0"); }
}
