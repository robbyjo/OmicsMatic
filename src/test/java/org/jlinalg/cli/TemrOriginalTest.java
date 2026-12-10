/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TemrOriginalTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private int run(String op,String...args) {
        try(var out=new PrintStream(messages)) { return TemrOriginal.run(op,args,out,out); }
    }
    @Test void exposesInputsAndPrivateSetup() {
        assertEquals(0,run("fit-original","--help"));
        assertTrue(messages.toString().contains("--populations"));
        assertTrue(messages.toString().contains("--library"));
        assertTrue(messages.toString().contains("auxiliary"));
        assertEquals(2,run("other-original","--help"));
    }
    @Test void missingRuntimeGivesActionableSkip() throws Exception {
        Path out=root.resolve("result");
        assertEquals(3,run("fit-original","--library",root.resolve("absent").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(out.resolve("temr.tsv")));
    }
    @Test void rejectsAnUnrecognizedRuntimeReceipt() throws Exception {
        Files.writeString(root.resolve("TEMR-source.properties"),"version=0.1.0\nsource_commit=unknown\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->TemrOriginal.identify(root));
    }
    @Test void rejectsUnsupportedOptimizerAndOption() {
        assertEquals(2,run("fit-original","--method","unsupported","--out",root.resolve("bad").toString()));
        assertEquals(2,run("fit-original","--typo","x","--out",root.resolve("bad2").toString()));
    }
    @Test void checksReturnedShapeWhileKeepingNonfiniteFields() throws Exception {
        Path t=root.resolve("table.tsv");
        String h="population\tbeta\tstat\tp_value";
        Files.writeString(t,h+"\nA\t0.2\t-3.1\t0.08\nB\tNA\t-Inf\tNaN\n");
        assertEquals(3,TemrOriginal.inspect(t,h,2,1));
        assertThrows(IOException.class,()->TemrOriginal.inspect(t,h,3,1));
        assertThrows(IOException.class,()->TemrOriginal.inspect(t,"different",2,1));
    }
}
