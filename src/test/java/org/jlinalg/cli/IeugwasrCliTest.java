/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class IeugwasrCliTest {
    @TempDir Path root;
    private Path panel,ids,dir;
    private final ByteArrayOutputStream text=new ByteArrayOutputStream();

    @BeforeEach void fixture() throws IOException {
        panel=root.resolve("reference set");
        ids=root.resolve("ids.tsv");
        dir=root.resolve("result");
        Files.writeString(ids,"rsid\nsecond\n001\nabsent\n001\nfixed\n");
        Files.writeString(file("fam"),"f a 0 0 1 1\nf b 0 0 2 1\nf c a b 1 1\nf d 0 0 1 1\nf e 0 0 1 1\n");
        Files.writeString(file("bim"),"1 001 0 20 T C\n1 skip 0 21 A T\n1 second 0 22 T G\n2 fixed 0 10 T C\n");
        // Founders (a,b,d,e) have A1 counts (2,1,0,2) and (0,1,2,missing).
        Files.write(file("bed"),new byte[]{108,27,1,(byte)200,0,0,0,11,1,0,0});
    }
    private Path file(String ext) { return Path.of(panel+"."+ext); }
    private int run(String... extra) {
        var cmd=new ArrayList<>(List.of("matrix","--input",ids.toString(),"--bfile",panel.toString(),"--out",dir.toString()));
        Collections.addAll(cmd,extra);
        var ps=new PrintStream(text);
        return IeugwasrCli.run(cmd.toArray(String[]::new),ps,ps);
    }
    private void fails(int code) throws IOException {
        assertEquals(code,run(),text::toString);
        assertFalse(Files.exists(dir.resolve("matrix.tsv")));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
    }
    @Test void foundersAndPairwiseMissing() throws IOException {
        assertEquals(0,run(),text::toString);
        assertEquals(List.of("variant\t001_T_C\tsecond_T_G\tfixed_T_C","001_T_C\t1.0\t-1.0\tNaN",
                "second_T_G\t-1.0\t1.0\tNaN","fixed_T_C\tNaN\tNaN\tNaN"), Files.readAllLines(dir.resolve("matrix.tsv")));
        assertTrue(Files.readString(dir.resolve("variants.tsv")).contains("second_T_G\t3"));
        String q=Files.readString(dir.resolve("requests.tsv"));
        assertTrue(q.contains("001\t2\ttrue") && q.contains("absent\t1\tfalse"));
    }
    @Test void acrossMachineWords() throws IOException {
        StringBuilder fam=new StringBuilder();
        for (int i=0;i<129;i++) fam.append("f ").append(i+1).append(" 0 0 1 1\n");
        Files.writeString(file("fam"),fam);
        byte[] b=new byte[3+4*33]; b[0]=108;b[1]=27;b[2]=1;
        b[3+32]=3; b[3+2*33+16]=3;
        Files.write(file("bed"),b);
        assertEquals(0,run("--labels","id"),text::toString);
        var row=Files.readAllLines(dir.resolve("matrix.tsv")).get(1).split("\t");
        assertEquals("001",row[0]);
        assertEquals(-1.0/128,Double.parseDouble(row[2]),1e-14);
    }
    @Test void noOverlap() throws IOException {
        var b=Files.readAllBytes(file("bed"));b[3]=(byte)72;b[4]=1;b[7]=5;b[8]=3;
        Files.write(file("bed"),b);
        assertEquals(0,run());
        assertTrue(Files.readAllLines(dir.resolve("matrix.tsv")).get(1).endsWith("\t1.0\tNaN\tNaN"));
    }
    @Test void missingBed() throws IOException { Files.delete(file("bed")); fails(3); }
    @Test void invalidHeader() throws IOException { Files.writeString(ids,"marker\n001\n"); fails(2); }
    @Test void noMatchingIds() throws IOException { Files.writeString(ids,"rsid\nmissing\n"); fails(2); }
    @Test void wrongOrientation() throws IOException {
        byte[] b=Files.readAllBytes(file("bed"));b[2]=0;Files.write(file("bed"),b);fails(2);
    }
    @Test void malformedBed() throws IOException { Files.write(file("bed"),new byte[]{108,27,1});fails(2); }
    @Test void duplicateBim() throws IOException {
        Files.writeString(file("bim"),Files.readString(file("bim")).replace("skip","001"));fails(2);
    }
    @Test void rejectSexChromosome() throws IOException {
        Files.writeString(file("bim"),Files.readString(file("bim")).replace("2 fixed","X fixed"));fails(2);
    }
    @Test void checkDuplicateSamples() throws IOException {
        Files.writeString(file("fam"),Files.readString(file("fam")).replace("f d ","f a "));fails(2);
    }
    @Test void neverOverwrite() throws IOException {
        assertEquals(0,run());
        String saved=Files.readString(dir.resolve("matrix.tsv"));
        assertEquals(2,run("--labels","id"));
        assertEquals(saved,Files.readString(dir.resolve("matrix.tsv")));
    }
}
