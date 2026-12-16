/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Genes2GenesCliTest {
    @TempDir Path tmp;

    private static final String EXPR = "cell\tB\tA\tother\trare\nc\t2\t3\t1\t0\na\t2\t6\t4\t100\nb\t3\t5\t2\t100\n";
    private static final String GRID = "point\tpseudotime\n0\t0\n1\t0.5\n2\t1\n";
    private static final String CELLS = "trajectory\tcell\tpseudotime\nreference\ta\t0\nreference\tb\t0.1\n"
            + "reference\tc\t1\nquery\ta\t0\nquery\tb\t0.2\nquery\tc\t1\n";

    private void check(String cells, String grid, String expr, String genes, int code, String reason) throws Exception {
        Path out=tmp.resolve("out");
        String[] args = {"align","--cells",Files.writeString(tmp.resolve("cells"),cells).toString(),
                "--grid",Files.writeString(tmp.resolve("grid"),grid).toString(),
                "--genes",Files.writeString(tmp.resolve("genes"),genes).toString(),
                "--reference",Files.writeString(tmp.resolve("expr"),expr).toString(),
                "--query",Files.writeString(tmp.resolve("query"),EXPR).toString(),
                "--python",tmp.resolve("absent").toString(),"--out",out.toString()};
        var err = new ByteArrayOutputStream();
        assertEquals(code,Genes2GenesCli.run(args,System.out,new PrintStream(err)),err.toString());
        assertTrue(err.toString().contains(reason),err.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        for (var product:List.of("provider","alignments.tsv","aggregate.tsv","trends.tsv"))
            assertFalse(Files.exists(out.resolve(product)));
    }

    @Test void noRuntime() throws Exception { check(CELLS,GRID,EXPR,"gene\nB\nA\n",3,"absent"); }
    @Test void invalidGrid() throws Exception { check(CELLS,GRID.replace("0.5","0.2"),EXPR,"gene\nA\n",2,"uniform"); }
    @Test void unmatchedCell() throws Exception { check(CELLS,GRID,EXPR.replace("c\t","q\t"),"gene\nA\n",2,"Unknown"); }
    @Test void unscaled() throws Exception { check(CELLS.replace("0.1","1.2"),GRID,EXPR,"gene\nA\n",2,"outside"); }
    @Test void duplicated() throws Exception { check(CELLS.replace("query\tc","query\tb"),GRID,EXPR,"gene\nA\n",2,"Duplicate"); }
    @Test void rareGene() throws Exception { check(CELLS,GRID,EXPR,"gene\nrare\n",2,"detected"); }
    @Test void nonInteger() throws Exception { check(CELLS,GRID,EXPR.replace("100","10.1"),"gene\nA\n",2,"Invalid expression"); }

    @Test void cellsGenesAndDenominator() throws Exception {
        var times = new LinkedHashMap<String,Double>();
        times.put("a",0.0); times.put("b",0.5); times.put("c",1.0);
        var m = new HashMap<String,Object>();
        Genes2GenesCli.prepare(Files.writeString(tmp.resolve("input"),EXPR),times,List.of("A","B"),true,tmp,"ref",m);
        String[] first = Files.readAllLines(tmp.resolve("ref.tsv")).get(1).split("\t");
        assertEquals(3,m.get("ref_features_detected_in_three_cells"));
        assertEquals("a",first[0]);
        assertEquals(6/(12/10000.0),Double.parseDouble(first[2]),1e-13);
        assertEquals(2/(12/10000.0),Double.parseDouble(first[3]),1e-13);
    }

    @Test void pathControls() throws Exception {
        assertEquals(3.0/5,Genes2GenesCli.pathSimilarity("MWVDI",3),1e-12);
        assertThrows(IOException.class,()->Genes2GenesCli.pathSimilarity("MMI",3));
        assertThrows(IOException.class,()->Genes2GenesCli.pathSimilarity("MM*",3));
        assertTrue(Genes2GenesCli.selected(.5,30));
        assertFalse(Genes2GenesCli.selected(.5001,31));
        assertFalse(Genes2GenesCli.selected(.25,29.9));
    }
}
