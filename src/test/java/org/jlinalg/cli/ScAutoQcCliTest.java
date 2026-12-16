/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScAutoQcCliTest {
    @TempDir Path tmp;

    @Test void tiesPass() {
        assertTrue(ScAutoQcCli.pass(5,10));
        assertTrue(ScAutoQcCli.pass(6,11));
        assertFalse(ScAutoQcCli.pass(5,11));
    }
    @Test void lowestPassingLimitEvenIfNonmonotone() {
        int[] calls = {1,0,0,1,1,0};
        assertEquals(20,ScAutoQcCli.tier(calls,0));
        assertEquals(50,ScAutoQcCli.tier(calls,1));
        assertEquals(100,ScAutoQcCli.tier(new int[6],1));
    }
    private String data(int n) {
        var text = new StringBuilder("sample\tcell\tn_counts\tn_genes\tpercent_mito\tpercent_ribo\tpercent_hb\tpercent_top50\tpercent_soup\tpercent_spliced\n");
        for (int i=0;i<n;i++)
            text.append("sample1\tc"+i+"\t2000\t500\t20\t15\t0\t70\t3\t62\n");
        return text.toString();
    }
    private void check(String content,int code,String reason) throws Exception {
        Path path = tmp.resolve("input.tsv");
        if (content!=null) Files.writeString(path,content);
        Path out = tmp.resolve("out");
        var stderr = new ByteArrayOutputStream();
        int actual = ScAutoQcCli.run(new String[]{"classify","--input",path.toString(),
                "--python",tmp.resolve("absent").toString(),"--out",out.toString()},System.out,new PrintStream(stderr));
        assertEquals(code,actual,stderr.toString());
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains(code==3?"SKIP3":"FAIL2"),warning);
        assertTrue(stderr.toString().contains(reason),stderr.toString());
        assertFalse(Files.exists(out.resolve("cells.tsv")));
        assertFalse(Files.exists(out.resolve("metrics.tsv")));
    }
    @Test void missingFile() throws Exception { check(null,3,"input.tsv"); }
    @Test void missingEnvironment() throws Exception { check(data(10),3,"absent"); }
    @Test void negativeRate() throws Exception { check(data(10).replace("\t20\t","\t-2\t"),2,"percent_mito"); }
    @Test void smallSample() throws Exception { check(data(9),2,"ten cells"); }
    @Test void duplicateCell() throws Exception { check(data(10).replace("c5\t","c4\t"),2,"Duplicate"); }

    private Path review(String labels,int code) throws Exception {
        Path cells = Files.writeString(tmp.resolve("cells.tsv"),
                "sample\tcell\tqc_cluster\tcluster_20\nA\tid1\t3\t1\nB\tid1\t1\t0\n");
        Path path = Files.writeString(tmp.resolve("labels.tsv"),"sample\tcell\tcelltypist\n"+labels);
        Path out = tmp.resolve("review");
        assertEquals(code,ScAutoQcCli.run(new String[]{"review","--cells",cells.toString(),"--labels",
                path.toString(),"--limit","20","--out",out.toString()},System.out,System.err));
        return out;
    }
    @Test void failedClusterReview() throws Exception {
        Path out = review("B\tid1\tNeutrophils\nA\tid1\tOther\n",0);
        assertEquals("B\tid1\t1\tNeutrophils",Files.readAllLines(out.resolve("failed.tsv")).get(1));
        assertEquals("Neutrophils\t1",Files.readAllLines(out.resolve("labels.tsv")).get(1));
    }
    @Test void incompleteLabels() throws Exception {
        Path out = review("A\tid1\tOther\n",2);
        assertFalse(Files.exists(out.resolve("failed.tsv")));
    }
}
