/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
class GeomxOriginalTest {
    @TempDir Path temp;
    final ByteArrayOutputStream text=new ByteArrayOutputStream();
    final PrintStream stream=new PrintStream(text);
    private int call(String op,String out,String... extra) {
        var a=new ArrayList<>(List.of(op,"--out",temp.resolve(out).toString()));a.addAll(List.of(extra));
        return GeomxOriginal.run(a.toArray(String[]::new),stream,stream);
    }
    @Test void helpDescribesRealAssaysAndOriginalReturns() {
        assertEquals(0,GeomxOriginal.run(new String[]{"mixed-original","--help"},stream,stream));
        for(String t:List.of("q3-original","mixed-original","model.rds","--formula")) assertTrue(text.toString().contains(t));
    }
    @Test void requiresOneInputAndDistinctConfiguration() {
        assertEquals(2,call("q3-original","a","--counts","x","--rds","y"));
        assertEquals(2,call("q3-original","b","--counts","x","--metadata","m"));
        assertEquals(2,call("q3-original","c","--counts","x","--assay","y","--elt","z"));
        assertEquals(2,call("q3-original","d","--counts","x","--quantile","NaN"));
    }
    @Test void mixedModelsRequireExplicitMetadataAndValidAdjustment() {
        assertEquals(2,call("mixed-original","a","--counts","x","--group","group"));
        assertEquals(2,call("mixed-original","b","--rds","x","--group","group","--adjust","bad"));
        assertEquals(2,call("mixed-original","c","--rds","x","--group","group","--pairwise","yes"));
        assertEquals(2,call("mixed-original","d","--rds","x","--group","group","--quantile","0.6"));
    }
    @Test void missingAssayOrRuntimeReportsRestoration() throws Exception {
        assertEquals(3,call("q3-original","a","--counts",temp.resolve("missing").toString()));
        Path p=Files.writeString(temp.resolve("x.tsv"),"feature\tA\tB\nG\t5\t8\n");
        assertEquals(3,call("q3-original","b","--counts",p.toString(),"--rscript",temp.resolve("no-R").toString()));
    }
}
