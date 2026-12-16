/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GgBeeswarmCliTest {
    @TempDir Path temp;
    private static final String HEADER = "organ\tanno_group\tlogFC\n";

    private Path run(String rows, int status) throws Exception {
        var src = temp.resolve("input.tsv");
        if (rows != null) Files.writeString(src, HEADER + rows);
        Path dest = temp.resolve("out");
        var err = new ByteArrayOutputStream();
        assertEquals(status,GgBeeswarmCli.run(new String[]{"age-organ","--input",src.toString(),"--out",dest.toString()},
                System.out,new PrintStream(err)),err.toString());
        if (status != 0) {
            assertTrue(err.toString().contains(status == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(dest.resolve("points.tsv")));
        }
        return dest;
    }

    @Test void tiesUseFirstRank() throws Exception {
        var x = GgBeeswarmCli.offsets(new double[]{1,1,1,1},.4,false);
        assertArrayEquals(new double[]{0,-.2,.2,-.3},x,1e-10);
    }
    @Test void singleton() throws Exception {
        assertArrayEquals(new double[]{0},GgBeeswarmCli.offsets(new double[]{1},.4,false));
    }
    @Test void sourceComparison() throws Exception {
        double[] y = {1,2,3};
        var x = GgBeeswarmCli.offsets(y,.4,false);
        assertEquals(.199794,x[2],1e-6);
        assertNotEquals(x[2],GgBeeswarmCli.offsets(y,.4,true)[2]);
    }
    @Test void pooledOrderAndPanelMedians() throws Exception {
        Path d = run("colon\tA\t1\nileum\tB & C\t0\nileum\tA\t9\nileum\tA\t7\n",0);
        var m = Files.readAllLines(d.resolve("medians.tsv"));
        assertTrue(m.get(1).startsWith("ileum\tA\t1\t2\t7.0\t8.0\t"));
        assertTrue(m.get(3).startsWith("colon\tA\t1\t1\t7.0\t1.0\t"));
        var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(d.resolve("age-organ.svg").toFile());
        assertEquals(7,doc.getElementsByTagName("circle").getLength());
        assertTrue(doc.getDocumentElement().getTextContent().contains("B & C"));
    }
    @Test void unsupportedOrgan() throws Exception { run("other\tA\t1\n",2); }
    @Test void missingAnnotation() throws Exception { run("colon\tNA\t1\n",2); }
    @Test void nonfinite() throws Exception { run("ileum\tA\tInf\n",2); }
    @Test void missingFile() throws Exception { run(null,3); }
}
