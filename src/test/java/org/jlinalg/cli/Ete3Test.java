/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class Ete3Test {
    @TempDir Path root;
    private Path file(String name,String text) throws IOException {
        return Files.writeString(root.resolve(name),text);
    }
    private String run(int code,String... args) {
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(code,Ete3Cli.run(args,log,log),bytes::toString);
        }
        return bytes.toString();
    }
    @Test void globalLoggingFlagsGoThroughDispatcher() throws IOException {
        var bytes=new ByteArrayOutputStream();
        Path aa=file("plain.fa",">a\nMK\n>b\nM-\n");
        Path dna=file("paired.fa",">b\nATG\n>a\nATGAAA\n");
        Path out=root.resolve("native");
        try (var sink=new PrintStream(bytes)) {
            assertEquals(0,JLinAlgCli.run(new String[]{"ete3","project","--alignment",aa.toString(),
                    "--cds",dna.toString(),"--out",out.toString(),"--no-config","--no-log"},sink,sink),
                    bytes::toString);
        }
        assertEquals(">a\nATGAAA\n>b\nATG---\n",Files.readString(out.resolve("codon.fa")));
        assertFalse(Files.exists(root.resolve("native.log")));
    }
    @Test void explainsTree() {
        String help=run(0,"build","--help");
        assertTrue(help.contains("placeholder") && help.contains("SKIP3"));
    }
    @Test void projectsWithShuffledCDS() throws IOException {
        Path aa=file("proteins.fa",">alpha\nM-K\n>beta\nAA-\n");
        Path dna=file("cds.fa",">beta\nGCTGCC\n>alpha\nATGAAG\n");
        Path out=root.resolve("projected");
        run(0,"project","--cds",dna.toString(),"--alignment",aa.toString(),"--out",out.toString());
        assertEquals(">alpha\nATG---AAG\n>beta\nGCTGCC---\n",Files.readString(out.resolve("codon.fa")));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed"));
        assertFalse(Files.exists(out.resolve("fasttree")));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("codon_columns\t9"));
    }
    @Test void skipWhenNotInstalled() throws IOException {
        var a=file("aa",">x\nMAK\n>y\nMK\n");
        Path dest=root.resolve("no-ete");
        assertTrue(run(3,"build","--protein",a.toString(),"--runtime",root.toString(),
                "--tree","none","--out",dest.toString()).contains("SKIP3"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("install.py"));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(dest.resolve("protein.fa")));
    }
    @Test void skipMissingInput() throws IOException {
        Path dst=root.resolve("empty");
        assertTrue(run(3,"project","--alignment",root.resolve("absent").toString(),"--cds","missing.dna",
                "--out",dst.toString()).contains("SKIP3"));
        assertFalse(Files.exists(dst.resolve("codon.fa")));
    }
    @Test void mismatchLeavesOnlyDiagnostics() throws IOException {
        Path aa=file("aa",">x\nMK\n>y\nA-\n");
        Path dna=file("dna",">x\nATGAAG\n>y\nTTT\n");
        Path dst=root.resolve("failed");
        assertTrue(run(2,"project","--alignment",aa.toString(),"--cds",dna.toString(),
                "--out",dst.toString()).contains("FAIL2"));
        assertTrue(Files.readString(dst.resolve("WARNINGS.md")).contains("FAIL2"));
        assertTrue(Files.readString(dst.resolve("analysis-status.json")).contains("failed"));
        for (String s:List.of("codon.fa","summary.tsv","run")) assertFalse(Files.exists(dst.resolve(s)));
    }
    @Test void refusesAmbiguousTree() {
        for (String tree:List.of("auto","codon","protein"))
            assertTrue(run(2,"build","--protein","a","--runtime","r","--tree",tree,
                    "--out",root.resolve("dir").toString()).contains("FAIL2"));
        run(2,"build","--protein","a","--runtime","r","--tree","none","--fasttree","ft",
                "--out",root.resolve("dir").toString());
        run(2,"build","--protein","a","--runtime","r","--out",root.resolve("dir").toString());
        assertFalse(Files.exists(root.resolve("dir")));
    }
    @Test void preservesExistingDirectory() throws IOException {
        Path file=file("important","keep");
        run(2,"project","--alignment","x","--cds","y","--out",root.toString());
        assertEquals("keep",Files.readString(file));
    }
    @Test void rejectsDifferentPairBeforeUsingRuntime() throws IOException {
        Path aa=file("aa",">x\nMK\n>y\nAA\n");
        Path nt=file("nt",">x\nATGAAG\n>z\nGCAGCA\n");
        String msg=run(2,"build","--runtime","missing","--protein",aa.toString(),"--tree","none",
                "--cds",nt.toString(),"--out",root.resolve("b").toString());
        assertTrue(msg.contains("CDS IDs"));
    }
}
