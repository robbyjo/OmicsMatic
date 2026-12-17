/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

final class NeuronChatCliTest {
    @TempDir Path root;
    private static final String HEADER="interaction\tsender\treceiver\traw\tp\tweight\tstatus\n";

    private Path input(String name,String content) throws IOException {
        return Files.writeString(root.resolve(name),content);
    }

    private String block(String id,double... weights) {
        var sb=new StringBuilder();
        int k=0;
        for (String s:List.of("A","B")) for (String r:List.of("A","B")) {
            double v=weights[k++];
            sb.append(id+"\t"+s+"\t"+r+"\t"+v+"\t0\t"+v+"\ttested\n");
        }
        return sb.toString();
    }

    private int run(String... args) {
        List<String> all=new ArrayList<>(List.of(args));
        all.addAll(List.of("--out",root.resolve("result").toString()));
        var stream=new PrintStream(new ByteArrayOutputStream());
        return NeuronChatCli.run(all.toArray(String[]::new),stream,stream);
    }

    private int compare(String a,String b,String... extra) throws IOException {
        List<String> args=new ArrayList<>(List.of("compare","--matrix",input("a",HEADER+a).toString(),
                "--matrix-b",input("b",HEADER+b).toString()));
        Collections.addAll(args,extra);
        return run(args.toArray(String[]::new));
    }

    private void failure(int code) throws IOException {
        assertTrue(Files.readString(root.resolve("result/WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        assertTrue(Files.readString(root.resolve("result/analysis-status.json")).contains("\"exit_code\":"+code));
        assertFalse(Files.exists(root.resolve("result/contrast.tsv")));
        assertFalse(Files.exists(root.resolve("result/edges.tsv")));
    }

    @Test void equalTotalsAndOrderIndependent() throws IOException {
        String a=block("x",.5,0,0,0)+block("y",0,0,0,.5);
        var b=new ArrayList<>(Arrays.asList((block("y",0,0,1,0)+block("x",0,1,0,0)).split("\n")));
        Collections.reverse(b);
        assertEquals(0,compare(a,String.join("\n",b)+"\n"));
        List<String> values=Files.readAllLines(root.resolve("result/contrast.tsv"));
        assertEquals("A\tA\t0.5\t0.0\t0.0\t-0.5",values.get(1));
        assertEquals("B\tA\t0.0\t1.0\t0.5\t0.5",values.get(3));
        assertEquals("A\t0.0\t0.0",Files.readAllLines(root.resolve("result/groups.tsv")).get(1));
    }

    @Test void selectedUsesStrictFifthPercentile() throws IOException {
        String a=block("x",.1,.1,.5,.5)+block("y",1,1,1,1);
        String b=block("x",1,.5,0,.5)+block("y",1,1,1,1);
        assertEquals(0,compare(a,b,"--interaction","x"));
        assertEquals("A\tA\t0.0\t1.0\t0.5\t0.5",Files.readAllLines(root.resolve("result/contrast.tsv")).get(1));
        assertEquals("A\t0.75\t0.0",Files.readAllLines(root.resolve("result/groups.tsv")).get(1));
    }

    @Test void absentPair() throws IOException {
        String a=block("x",1,0,0,1); assertEquals(2,compare(a,a,"--interaction","absent")); failure(2);
    }
    @Test void rejectDuplicate() throws IOException {
        String a=block("x",1,0,0,1); assertEquals(2,compare(a+a,a)); failure(2);
    }
    @Test void rejectPartial() throws IOException {
        String a=block("x",1,0,0,1); assertEquals(2,compare(a.substring(a.indexOf('\n')+1),a)); failure(2);
    }
    @Test void rejectZeroTotal() throws IOException {
        assertEquals(2,compare(block("x",1,0,0,1),block("x",0,0,0,0))); failure(2);
    }
    @Test void rejectDifferentInteractions() throws IOException {
        assertEquals(2,compare(block("x",1,0,0,1),block("y",1,0,0,1))); failure(2);
    }
    @Test void rejectNonfinite() throws IOException {
        assertEquals(2,compare(block("x",1,0,0,1),block("x",1,Double.NaN,0,0))); failure(2);
    }
    @Test void rejectIncorrectRawValue() throws IOException {
        String a=block("x",1,0,0,1);
        assertEquals(2,compare(a,a.replace("1.0\t0\t1.0","0.1\t0\t1.0"))); failure(2);
    }
    @Test void missingRuntime() throws IOException {
        assertEquals(3,run("infer","--input","input.tsv","--rscript",root.resolve("none").toString())); failure(3);
    }
    @Test void changedSource() throws IOException {
        Path r=Path.of(System.getProperty("java.home"),"bin",File.separatorChar=='\\'?"java.exe":"java");
        assertEquals(2,run("infer","--input",input("x","unused").toString(),"--rscript",r.toString(),
                "--source-file",input("script","stop()").toString())); failure(2);
    }
    @Test void missingMatrix() throws IOException {
        assertEquals(3,run("compare","--matrix",root.resolve("no").toString(),"--matrix-b","missing")); failure(3);
    }
    @Test void help() {
        var s=new ByteArrayOutputStream();
        assertEquals(0,NeuronChatCli.run(new String[]{"--help"},new PrintStream(s),System.err));
        assertTrue(s.toString().contains("neuronchat infer"));
        assertTrue(s.toString().contains("neuronchat compare"));
    }
}
