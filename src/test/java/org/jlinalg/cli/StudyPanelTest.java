/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyPanelTest {
    @TempDir Path tmp;
    Path dest;
    private static final String[] BALANCE={"--id","id","--target","ref","--values","x"};

    private int invoke(String op, String data, String... opts) throws IOException {
        Path input=tmp.resolve(UUID.randomUUID()+".tsv");
        if (data!=null) Files.writeString(input,data.replace('|','\t').replace(';','\n'));
        dest=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(opts));
        var log=new ByteArrayOutputStream();
        int status;
        try (var sink=new PrintStream(log)) {
            status=StudyStatsCli.run(args.toArray(String[]::new),sink,sink);
        }
        if (status!=0) {
            assertTrue(log.toString().contains(status==3 ? "SKIP3" : "FAIL2"),log.toString());
            assertFalse(Files.exists(dest.resolve("results.tsv")));
        }
        return status;
    }

    private double value(int row,int col) throws IOException {
        return Double.parseDouble(Files.readAllLines(dest.resolve("results.tsv")).get(row).split("\t")[col]);
    }

    @Test void balanceNormalizesToTargetCount() throws Exception {
        assertEquals(0,invoke("balance","id|ref|x;a|0|0;b|1|0.25;c|0|1;d|1|0.25;",BALANCE));
        assertEquals(1.5,value(1,2),1e-9);
        assertEquals(1,value(2,2));
        assertEquals(0.5,value(3,2),1e-9);
        assertTrue(Files.exists(dest.resolve("balance.tsv")));
    }

    @Test void balanceRejectsInvalidGroupsAndNoOverlap() throws Exception {
        for (String row : List.of("a|1|0.5","c|1|1","c|1|1.1","c|2|0.5","c|0|0.5","c|1|NaN"))
            assertEquals(2,invoke("balance","id|ref|x;a|0|0;b|0|1;"+row,BALANCE));
        assertEquals(2,invoke("balance","id|ref|x|y;a|0|0|2;b|0|1|3;c|0|2|4;d|1|1|3;",
                "--id","id","--target","ref","--values","x,y"));
        assertEquals(2,invoke("balance","id|ref|x|y;a|0|0|0;b|0|1|0;c|0|0|1;d|1|.8|.8;",
                "--id","id","--target","ref","--values","x,y"));
    }

    @Test void generalDominanceAccountsForOverlap() throws Exception {
        assertEquals(0,invoke("dominance","id|y|a|b;y|1|.5|.4;a|.5|1|.2;b|.4|.2|1;"));
        double r2=(.25+.16-2*.5*.4*.2)/.96;
        assertEquals((.25+r2-.16)/2,value(1,1),1e-12);
        assertEquals(r2,value(1,1)+value(2,1),1e-12);
        assertEquals(100,value(1,2)+value(2,2),1e-10);
        assertEquals(1,value(1,3));
        assertEquals(5,Files.readAllLines(dest.resolve("conditional.tsv")).size());
    }

    @Test void zeroSignalHasNoPercentages() throws Exception {
        assertEquals(0,invoke("dominance","id|y|a|b;y|1|0|0;a|0|1|.2;b|0|.2|1;"));
        assertEquals(1.5,value(1,3));
        assertTrue(Files.readString(dest.resolve("results.tsv")).contains("\tNA\t"));
        assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
    }

    @Test void dominanceRejectsInvalidMatrix() throws Exception {
        for (String invalid : List.of("a|.2|1|1;b|.2|1|1","a|.3|1|.1;b|.2|.1|1","z|.2|1|0","a|.2|1|-.99;b|.2|-.99|1"))
            assertEquals(2,invoke("dominance","id|y|a|b;y|1|.2|.2;"+invalid));
    }

    @Test void forestEscapesLabelsAndDefaultsToUnpooled() throws Exception {
        assertEquals(0,invoke("forest","group|effect|se;<A&B>|.1|.2;B|.4|.1;"));
        assertEquals(3,Files.readAllLines(dest.resolve("results.tsv")).size());
        assertEquals(.1-.2*1.959963984540054,value(1,3),1e-14);
        assertEquals(.2,value(1,5),1e-14);
        assertTrue(Files.readString(dest.resolve("forest.svg")).contains("&lt;A&amp;B&gt;"));
    }

    @Test void commonEffectRequiresOptIn() throws Exception {
        assertEquals(0,invoke("forest","group|effect|se;A|1|2;B|3|1;","--pool","fixed"));
        assertEquals(2.6,value(3,1),1e-12);
        assertEquals(Math.sqrt(.8),value(3,2),1e-12);
        assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
        for (String row : List.of("B|1|0","A|2|1","B|2|NaN","B|1|-1",""))
            assertEquals(2,invoke("forest","group|effect|se;A|1|2;"+row,"--pool","fixed"));
    }

    @Test void missingInputsSkipAllThree() throws Exception {
        for (String op : List.of("balance","dominance","forest")) assertEquals(3,invoke(op,null));
    }
}
