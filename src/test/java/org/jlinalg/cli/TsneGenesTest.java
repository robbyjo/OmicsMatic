/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.embedding.Tsne;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class TsneGenesTest {
    @TempDir Path tmp;
    private static final String MATRIX = "gene_id\tc\tb\ta\td\n"
        + "b\t8\t6\t4\t2\na\t1\t3\t5\t7\nc\t1\t2\t3\t2\nd\t3\t9\t6\t0\n";
    private Path file(String name, String text) throws Exception {
        return Files.writeString(tmp.resolve(name),text);
    }
    private TsneGenes select(String s, Map<String,String> opts, List<String> warnings) throws Exception {
        return TsneGenes.select(file("matrix",s),opts,Tsne.Metric.SPEARMAN,new HashMap<>(),warnings);
    }
    @Test void madCutoffOrderingAndExclusions() throws Exception {
        var warnings = new ArrayList<String>();
        var opts = Map.of("top-mad","1","exclude-genes",file("excluded","gene_id\nd\nunknown\n").toString());
        var x = select(MATRIX,opts,warnings);
        assertEquals(List.of("c","b","a","d"),x.samples());
        assertArrayEquals(new String[]{"1","a","2.0"},x.features().get(0));
        assertTrue(warnings.get(0).contains("absent"));
        assertTrue(warnings.get(1).contains("tie"));
        assertEquals(2, TsneGenes.mad(new double[]{6,4,9}));
    }

    @Test void explicitAnnotations() throws Exception {
        String data=MATRIX.replace("gene_id\t","gene_id\tname\t")
                .replaceAll("\n([abcd])\t","\n$1\ttext\t");
        var opts = Map.of("top-mad","3","gene-annotations","name");
        assertEquals(List.of("c","b","a","d"),select(data,opts,new ArrayList<>()).samples());
        assertThrows(IOException.class, () -> select(MATRIX,opts,new ArrayList<>()));
    }

    @Test void panelOrderAndTranspose() throws Exception {
        var g=select(MATRIX,Map.of("gene-list",file("genes","gene_id\nc\nb\na\n").toString()),new ArrayList<>());
        assertArrayEquals(new double[]{1,8,1},g.observations()[0]);
        assertArrayEquals(new double[]{2,2,7},g.observations()[3]);
        assertEquals("0.5",g.features().get(0)[2]);
    }

    @Test void refuseDuplicatesNonfiniteDataAndMissingGenes() throws Exception {
        var opts = Map.of("top-mad","2");
        for (String bad : List.of(MATRIX.replace("\tc\tb","\tc\tc"), MATRIX.replace("\nb\t","\na\t"),
                MATRIX.replace("1\t2\t3","NaN\t2\t3"),MATRIX.replace("3\t9","3"))) {
            assertThrows(Exception.class, () -> select(bad,opts,new ArrayList<>()));
        }
        for (String panel : List.of("gene_id\na\na\n","gene_id\ne\n","gene_id\n","gene\na\n")) {
            var fixed=Map.of("gene-list",file("genes",panel).toString());
            assertThrows(Exception.class, () -> select(MATRIX,fixed,new ArrayList<>()));
        }
    }

    private int run(String method, String name, String... args) throws Exception {
        var cmd = new ArrayList<>(List.of("cell-embed","--method",method,"--no-config",
            "--out",tmp.resolve(name).toString(),"--metric","spearman","--matrix",file("input",MATRIX).toString()));
        cmd.addAll(List.of(args));
        var buf = new ByteArrayOutputStream();
        var stream = new PrintStream(buf);
        return JLinAlgCli.run(cmd.toArray(String[]::new),stream,stream);
    }

    @Test void missingListMeansSkipWithReadableWarning() throws Exception {
        assertEquals(3,run("tsne","skip","--gene-list",tmp.resolve("absent").toString()));
        assertFalse(Files.exists(tmp.resolve("skip/results.tsv")));
        assertTrue(Files.readString(tmp.resolve("skip/WARNINGS.md")).startsWith("# ANALYSIS SKIPPED\n\n"));
        assertTrue(Files.readString(tmp.resolve("skip/analysis-status.json")).endsWith("}\n"));
    }

    @Test void undefinedRanksAndConflictingOptionsFailClosed() throws Exception {
        assertEquals(2,run("tsne","constant","--top-mad","1","--perplexity","2"));
        assertTrue(Files.readString(tmp.resolve("constant/WARNINGS.md")).contains("constant observation"));
        assertEquals(2,run("tsne","conflict","--top-mad","2","--gene-list","missing"));
        for (String name : List.of("constant","conflict")) {
            assertFalse(Files.exists(tmp.resolve(name+"/results.tsv")));
            assertFalse(Files.exists(tmp.resolve(name+"/features.tsv")));
        }
        assertEquals(2,run("harmony","bad"));
    }
}
