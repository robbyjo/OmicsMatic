/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CornetoCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    private static final String HEAD = "source,target,edge_pred_val,target_pred_val,source_pred_val,source_type,target_type,edge_type";
    private static final String ROW = "Long-A,B,1,-1,1,input,output,-1";
    private static final String ONE = HEAD+"\n"+ROW+"\n";
    private Path out() { return tmp.resolve("out"); }
    private String read(String file) throws IOException { return Files.readString(out().resolve(file)); }
    private int call(String... args) {
        var s = new PrintStream(bytes);
        return CornetoCli.run(args,s,s);
    }
    private int graph(String text,String profile) throws IOException {
        var src=Files.writeString(tmp.resolve("in.csv"),text);
        return call("graph","--input",src.toString(),"--profile",profile,"--out",out().toString());
    }
    private void fail(String text) throws IOException {
        assertEquals(2,graph(text,"network"));
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
        assertFalse(Files.exists(out().resolve("network.dot")));
    }

    @Test void help() { assertEquals(0,call("--help")); assertTrue(bytes.toString().contains("TFF2")); }
    @Test void unknownVerb() { assertEquals(2,call("solve")); }
    @Test void missingProfile() { assertEquals(2,call("graph","--out",out().toString())); }
    @Test void wrongProfile() throws Exception { assertEquals(2,graph(ONE,"auto")); }
    @Test void missingData() throws Exception {
        assertEquals(3,call("graph","--input",tmp.resolve("missing").toString(),"--profile","network","--out",out().toString()));
        assertTrue(read("WARNINGS.md").contains("SKIP3"));
    }
    @Test void missingRendererIsAtomic() throws Exception {
        var src=Files.writeString(tmp.resolve("in.csv"),ONE);
        assertEquals(3,call("plot","--input",src.toString(),"--profile","network",
                "--dot",tmp.resolve("missing").toString(),"--out",out().toString()));
        assertTrue(read("WARNINGS.md").contains("SKIP3"));
        assertFalse(Files.exists(out().resolve("network.dot")));
    }
    @Test void signedGraph() throws Exception {
        assertEquals(0,graph(ONE,"network"),bytes.toString());
        assertEquals("""
                digraph {
                \tnode [fixedsize=true]
                \t"Long-A" [color=red fillcolor=lightcoral penwidth=2 shape=invtriangle style=filled]
                \tB [color=blue fillcolor=azure2 penwidth=2 shape=square style=filled]
                \t"Long-A" -> B [arrowhead=tee color=red penwidth=2]
                }
                """,read("network.dot"));
        assertTrue(read("manifest.yaml").contains("input_sha256"));
    }
    @Test void rejectsMarkup() throws Exception { fail(ONE.replace("Long-A","<unsafe>")); }
    @Test void rejectsPorts() throws Exception { fail(ONE.replace("Long-A","port:n")); }
    @Test void incompleteInput() throws Exception { fail(ONE.replace(",-1\n","\n")); }
    @Test void studyFrequencyRequired() throws Exception { assertEquals(2,graph(ONE,"study")); }
    @Test void noEstimates() throws Exception { fail(ONE.replace("Long-A","_aux")); }
    @Test void notFinite() throws Exception { fail(ONE.replace(",1,",",Infinity,")); }
    @Test void typedSigns() throws Exception {
        assertEquals(0,graph(ONE.replace("Long-A","NODE").replace(",1,-1,1,",",-0.3,0.2,-0.3,")
                .replace(",-1\n",",-0.4\n"),"network"));
        assertTrue(read("network.dot").contains("\"NODE\" -> B [arrowhead=normal]"));
        assertTrue(read("network.dot").contains("\"NODE\" [color=blue"));
    }
    @Test void ligandExemption() throws Exception {
        assertEquals(0,graph(HEAD+"\nA,B,0,0,0,input_ligand,output,0\n","network"));
        assertTrue(read("network.dot").contains("A [shape=plaintext]"));
        assertTrue(read("network.dot").contains("A -> B [arrowhead=normal]"));
    }
    @Test void tableBeforeClean() throws Exception {
        String csv=ONE+"C,D,0,0,1,input,output,1\nE,F,0,NaN,1,input,output,1\n_aux,F,0,-1,1,input,output,1\n";
        assertEquals(0,graph(csv,"network"));
        assertFalse(read("network.dot").contains("C -> D"));
        assertTrue(read("edges.tsv").contains("C\tD\t"));
        assertFalse(read("edges.tsv").contains("E\tF\t"));
        assertFalse(read("edges.tsv").contains("_aux"));
        assertTrue(read("WARNINGS.md").contains("zero-sign"));
    }
    @Test void indexedStudyCsv() throws Exception {
        assertEquals(0,graph(","+HEAD+",occurrence\n0,TFF3,B,1,-1,1,input,output,-1,0.1\n","study"));
        assertTrue(read("network.dot").contains("TFF2 -> B"));
        assertTrue(read("WARNINGS.md").contains("TFF3"));
    }
    @Test void genericNoCopy() throws Exception {
        assertEquals(0,graph(ONE.replace("Long-A","TFF3"),"network"));
        assertFalse(read("network.dot").contains("TFF2"));
    }
    @Test void missingRuns() throws Exception {
        assertEquals(2,graph(HEAD+",seed\n"+ROW+",0\n","seeds"));
    }
    @Test void repeatedRuns() throws Exception {
        var rows=new StringBuilder(HEAD+",seed\n");
        for(int i=0;i<100;i++) rows.append(ROW).append(',').append(i).append('\n');
        rows.append(ROW).append(",4\n").append(ROW.replace("Long-A","A_C")).append(",5\n");
        assertEquals(0,graph(rows.toString(),"seeds"),bytes.toString());
        assertTrue(read("edges.tsv").contains("Long-A\tB\t1.0\t1.01"));
        assertFalse(read("edges.tsv").contains("A_C"));
        assertTrue(read("WARNINGS.md").contains("above one"));
    }
}
