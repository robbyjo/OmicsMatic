package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScdsCliTest {
    @TempDir Path tmp;

    private List<String> options(String out) throws Exception {
        Files.writeString(tmp.resolve("counts"),"%%MatrixMarket matrix coordinate integer general\n3 5 7\n1 1 1\n1 2 2\n1 3 1\n1 3 1\n2 3 2\n2 4 1\n2 5 2\n");
        Files.writeString(tmp.resolve("genes"),"g1\ng2\ng3\n");
        Files.writeString(tmp.resolve("cells"),"c1\nc2\nc3\nc4\nc5\n");
        return new ArrayList<>(List.of("--matrix",tmp.resolve("counts").toString(),"--features",tmp.resolve("genes").toString(),
                "--barcodes",tmp.resolve("cells").toString(),"--sample","capture","--ntop","2","--out",tmp.resolve(out).toString()));
    }

    @Test void coexpressionCountsBothGeneOrdersAndKeepsInputBarcodes() throws Exception {
        var args=options("fit");
        args.addAll(List.of("--method","cxds","--calls","0.5"));
        assertEquals(0,ScdsCli.run(args.toArray(String[]::new),System.out,System.err));
        var rows=Files.readAllLines(tmp.resolve("fit/scores.tsv"));
        double tail=5*Math.pow(0.48,4)*0.52+Math.pow(0.48,5);
        assertEquals(-2*Math.log(tail),Double.parseDouble(rows.get(3).split("\t")[5]),1e-13);
        assertTrue(rows.get(3).endsWith("\ttrue"));
        assertEquals(List.of("c1","c2","c4","c5"),Files.readAllLines(tmp.resolve("fit/kept-barcodes.tsv")));
        assertEquals("1\tg1\t3",Files.readAllLines(tmp.resolve("fit/selected-genes.tsv")).get(1));
        assertFalse(Files.exists(tmp.resolve("fit/work")));
    }

    @Test void unavailableRuntimeSkipsWithoutPredictions() throws Exception {
        var args=options("skip");
        args.addAll(List.of("--method","bcds","--calls","none","--rscript",tmp.resolve("absent").toString()));
        assertEquals(3,ScdsCli.run(args.toArray(String[]::new),System.out,System.err));
        assertTrue(Files.readString(tmp.resolve("skip/WARNINGS.md")).contains("SKIPPED"));
        assertFalse(Files.exists(tmp.resolve("skip/scores.tsv")));
    }
}
