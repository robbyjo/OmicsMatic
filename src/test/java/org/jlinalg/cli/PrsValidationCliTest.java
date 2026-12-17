/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PrsValidationCliTest {
    @TempDir Path dir;
    static final String RAW="cohort\ttrait\tsample\toutcome\tbase\tnew\n";
    static final String DATA=RAW+"c\tx\ta\t1\t3\t1\nc\tx\tb\t1\t3\t2\nc\tx\tc\t0\t3\t-0.0\nc\tx\td\t0\t3\t1\n";
    static final String SUMMARY="cohort\ttrait\tmodel\tcases\tcontrols\tauc\tse\n";
    static final String SERIES=SUMMARY+"c\tx\ta\t30\t7\t0.6\t0.2\nc\tx\tb\t31\t8\t0.56\t0.05\n"
            +"c\tx\tc\t40\t1\t0.7\t0.16\nc\tx\td\t41\t3\t0.99\t0.1\n";

    Path run(String rows, int code, String rule, String scores) throws Exception {
        Path folder=Files.createTempDirectory(dir,"case"),file=folder.resolve("study.tsv"),out=folder.resolve("out");
        if (rows!=null) Files.writeString(file,rows);
        var args=new ArrayList<>(List.of(scores==null?"reported":"evaluate","--input",file.toString(),"--out",out.toString()));
        if (rule!=null) args.addAll(List.of("--case-rule",rule));
        if (scores!=null) args.addAll(List.of("--scores",scores));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(code,PrsValidationCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (code!=0) {
            assertTrue(log.toString().contains(code==2?"FAIL2":"SKIP3"));
            assertFalse(Files.exists(out.resolve("auc.tsv")));
        }
        return out;
    }

    @Test void tiedPairsAndPairedVariance() throws Exception {
        Path out=run(DATA,0,"all","base,new");
        var auc=Files.readAllLines(out.resolve("auc.tsv"));
        assertEquals(3,auc.size());
        assertEquals("0.5",auc.get(1).split("\t")[5]);
        assertEquals("0.875",auc.get(2).split("\t")[5]);
        String[] row=Files.readAllLines(out.resolve("paired.tsv")).get(1).split("\t");
        assertEquals("base",row[3]);
        assertEquals(0.375,Double.parseDouble(row[4]));
        assertEquals(Math.sqrt(0.03125),Double.parseDouble(row[5]),1e-14);
        assertFalse(String.join("",auc).contains("\ta\t"));
    }

    @Test void reverseAndIdenticalScores() throws Exception {
        String table=DATA.replace("3\t1\n","0\t1\n").replace("3\t2\n","0\t2\n")
                .replace("3\t-0.0","0\t-0.0");
        Path out=run(table,0,"all","new,base");
        assertTrue(Files.readString(out.resolve("paired.tsv")).contains("\t-0.375\t"));
        out=run(DATA.replaceAll("3\\t[^\\n]+","0\t-0.0"),0,"all","base,new");
        assertTrue(Files.readString(out.resolve("paired.tsv")).contains("\t0.0\t0.0\t0.0\t0.0"));
    }

    @Test void incompleteRowDroppedForAllModels() throws Exception {
        Path out=run(DATA+"c\tx\te\t0\tNA\t2\nc\tx\tf\tNA\t2\t2\n",0,"all","new,base");
        assertTrue(Files.readString(out.resolve("exclusions.tsv")).contains("*\tincomplete\t2"));
        for (String row:Files.readAllLines(out.resolve("auc.tsv")).subList(1,3)) assertTrue(row.contains("\t2\t2\t"));
    }

    @Test void groupedWithSingletonClass() throws Exception {
        Path out=run(DATA+"c\ty\ta\t1\t0\t0\nc\ty\tb\t0\t1\t1\nb\ty\ta\t0\t2\t2\n",0,"all","base,new");
        assertTrue(Files.readString(out.resolve("paired.tsv")).contains("c\ty\tnew\tbase\t0.0\tNA\tNA\tNA"));
        assertTrue(Files.readString(out.resolve("exclusions.tsv")).contains("class_absent"));
        assertEquals(5,Files.readAllLines(out.resolve("auc.tsv")).size());
    }

    @Test void reportedThresholdsAndUnclippedLimits() throws Exception {
        Path out=run(SERIES,0,"caption",null);
        assertEquals(4,Files.readAllLines(out.resolve("auc.tsv")).size());
        assertFalse(Files.exists(out.resolve("paired.tsv")));
        out=run(SERIES,0,"plot",null);
        var lines=Files.readAllLines(out.resolve("auc.tsv"));
        assertEquals(2,lines.size());
        var parts=lines.get(1).split("\t");
        assertEquals("d",parts[2]);
        assertEquals("supplied",parts[9]);
        assertEquals(1.186,Double.parseDouble(parts[8]),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("untruncated"));
    }

    @ParameterizedTest @ValueSource(strings={"base,base","sample","base,","missing","outcome"})
    void badColumns(String s) throws Exception { run(DATA,2,"all",s); }
    @ParameterizedTest @ValueSource(strings={"1\tNA\tNaN","0\tInfinity\t2","2\t1\t1","NA\tbad\t1","1\t\t2"})
    void badValuesEvenOnIncompleteRows(String s) throws Exception { run(DATA+"c\tx\te\t"+s+"\n",2,"all","new,base"); }
    @ParameterizedTest @ValueSource(strings={"0.1\t-0.2","1.1\t0","0.5\tNaN","0.4\tInfinity"})
    void invalidEstimates(String s) throws Exception { run(SERIES+"b\tg\tm\t3\t3\t"+s+"\n",2,"plot",null); }
    @Test void duplicateSampleOrModel() throws Exception {
        run(DATA+"c\tx\ta\tNA\tNA\tNA\n",2,"all","base");
        run(SERIES+"c\tx\ta\t44\t6\t0.3\t0.1\n",2,"plot",null);
    }
    @Test void skipAbsentOrAllFiltered() throws Exception {
        run(null,3,"all","new");
        run(DATA,3,"caption","new");
        run(SUMMARY+"c\tx\tA\t1\t0\t0.6\t0.2\n",3,"all",null);
    }
    @Test void requireRule() throws Exception {
        run(DATA,2,null,"new");
        run(DATA,2,"guess","new");
    }
}
