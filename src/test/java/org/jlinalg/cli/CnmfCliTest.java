/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CnmfCliTest {
    @TempDir Path temp;

    private Path run(int code, String... options) throws Exception {
        var args = new ArrayList<>(List.of(options));
        Path out = temp.resolve("out");
        args.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        int status = CnmfCli.run(args.toArray(String[]::new),System.out,new PrintStream(bytes));
        assertEquals(code,status,bytes.toString());
        if (code!=0) {
            assertTrue(bytes.toString().contains(code==2 ? "FAIL2" : "SKIP3"));
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("top-genes.tsv")));
            assertFalse(Files.exists(out.resolve("engine")));
        }
        return out;
    }

    private Path report(String usage, String scores, int code) throws Exception {
        return run(code,"report","--spectra",Files.writeString(temp.resolve("scores"),"gene\t1\t2\n"+scores).toString(),
                "--usage",Files.writeString(temp.resolve("usage"),"cell\t1\t2\n"+usage).toString(),"--top","1");
    }

    @Test void rankStableAndNormalizeBeforeGrouping() throws Exception {
        Path d = report("01\t1\t0\nNA\t0\t2\n","X\t3\t-4\nY\t3\t-1\n",0);
        var rank = Files.readAllLines(d.resolve("top-genes.tsv"));
        assertEquals("1\t1\tX\t3.0",rank.get(1));
        assertEquals("2\t1\tY\t-1.0",rank.get(2));
        assertEquals("all\t2\t1\t0.5",Files.readAllLines(d.resolve("mean-usage.tsv")).get(1));
    }

    @Test void panGi() throws Exception {
        Path d = run(0,"report","--layout","pangi",
                "--usage",Files.writeString(temp.resolve("a"),"index,level_3_annot,cNMF_1,cNMF_2\nx,\"A,B\",3,1\ny,C,2,2\n").toString(),
                "--spectra",Files.writeString(temp.resolve("s"),",1,2\nX,1,2\nno_score,,\n").toString());
        var a=Files.readAllLines(d.resolve("mean-usage.tsv"));
        assertEquals(5,a.size());
        assertEquals(List.of("gene","no_score"),Files.readAllLines(d.resolve("unscored.tsv")));
        assertTrue(a.get(1).endsWith("\t1\t1\t0.75"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("Reduced"));
    }
    @Test void negative() throws Exception { report("x\t-1\t2\n","g\t1\t2\n",2); }
    @Test void allZero() throws Exception { report("x\t0\t0\n","g\t1\t2\n",2); }
    @Test void repeatedGene() throws Exception { report("x\t1\t1\n","g\t1\t2\ng\t1\t2\n",2); }
    @Test void repeatedCell() throws Exception { report("x\t1\t1\nx\t1\t1\n","g\t1\t2\n",2); }
    @Test void nonfinite() throws Exception { report("x\t1\t1\n","g\tNaN\t2\n",2); }
    @Test void missingCounts() throws Exception {
        run(3,"fit","--counts",temp.resolve("absent").toString(),"--k","2","--python","unused");
    }
    private void fit(int code, String body) throws Exception {
        run(code,"fit","--counts",Files.writeString(temp.resolve("raw"),"cell\ta\tb\n"+body).toString(),
                "--genes","2","--k","2","--python",temp.resolve("no-python").toString());
    }
    @Test void missingPython() throws Exception { fit(3,"x\t1\t2\ny\t2\t1\n"); }
    @Test void emptyGene() throws Exception { fit(2,"x\t1\t0\ny\t2\t0\n"); }
    @Test void fractionalCounts() throws Exception { fit(2,"x\t1.2\t1\ny\t2\t1\n"); }
    @Test void grids() throws Exception {
        assertEquals(76,CnmfRuntime.grid("5:80:1",44).size());
        assertEquals(36,CnmfRuntime.grid("10:80:2",64).size());
        assertThrows(IOException.class,()->CnmfRuntime.grid("10:80:2",55));
        assertThrows(IOException.class,()->CnmfRuntime.grid("10:81:2",64));
    }
}
