/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SeqinrCliTest {
    @TempDir Path dir;

    private Path call(int expected,String... args) throws Exception {
        var command=new ArrayList<>(List.of(args));
        Path output=dir.resolve(UUID.randomUUID().toString());
        command.addAll(List.of("--out",output.toString()));
        var buffer=new ByteArrayOutputStream();
        var log=new PrintStream(buffer);
        assertEquals(expected,SeqinrCli.run(command.toArray(String[]::new),log,log),buffer::toString);
        assertTrue(Files.isRegularFile(output.resolve("manifest.yaml")));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertFalse(Files.exists(output.resolve("run")));
        if (expected!=0) {
            String marker=expected==2?"FAIL2":"SKIP3";
            assertTrue(buffer.toString().contains(marker) && Files.readString(output.resolve("WARNINGS.md")).contains(marker));
            for (String name:List.of("measurements.tsv","mapping.tsv","support.tsv","transcripts.tsv"))
                assertFalse(Files.exists(output.resolve(name)));
        }
        return output;
    }

    private Path analyze(int rc,String ids,String contents,String mode) throws Exception {
        Path file=dir.resolve("test.fa.gz");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(file))) {
            zip.write(contents.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path names=Files.writeString(dir.resolve("ids"),"transcript\n"+ids+"\n");
        return call(rc,"analyze","--ids",names.toString(),"--fasta",file.toString(),"--names",mode);
    }

    @Test void legacyAndOffsets() throws Exception {
        Path d=analyze(0,"item",">item description\nac\n;ignore\nGTNw\n","seqinr");
        String[] f=Files.readAllLines(d.resolve("transcripts.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"item","EXACT",".","6","4","2"},Arrays.copyOf(f,6));
        assertEquals(0.5,Double.parseDouble(f[6]));
        assertEquals(0.4,Double.parseDouble(f[7]));
        assertEquals("0.0",f[8]);
        assertEquals("1.0",f[9]);
        assertEquals("1.0",f[10]);
    }

    @Test void exactAmbiguities() throws Exception {
        Path d=analyze(0,"a\nb\nc",">a\nACCGmkryvhdbN\n>b\nSwN\n>c\nNN\n","seqinr");
        var rows=Files.readAllLines(d.resolve("transcripts.tsv"));
        double original=Double.parseDouble(rows.get(1).split("\t")[7]);
        assertEquals((3+2./3+1+0.5+1+0.75+2./3+0.5+1)/12,original,1e-15);
        assertTrue(rows.get(2).contains("\tNA\t0.5\tNA\tNA\tNA"));
        assertTrue(rows.get(3).endsWith("\tNA\tNA\tNA\tNA\tNA"));
    }

    @Test void exactVersionsOnly() throws Exception {
        Path d=analyze(0,"ENST1.2\nENST2.4\nZ",">ENST2.4|gene\nact\n>ENST1.3|gene\ntga\n","gencode");
        var rows=Files.readAllLines(d.resolve("transcripts.tsv"));
        assertTrue(rows.get(1).startsWith("ENST1.2\tVERSION_MISMATCH\tENST1.3\tNA"));
        assertTrue(rows.get(2).startsWith("ENST2.4\tEXACT\t.\t3"));
        assertTrue(rows.get(3).startsWith("Z\tMISSING\t.\tNA"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("1 version mismatches"));
    }

    @Test void noIdSubstitution() throws Exception {
        Path d=analyze(0,"N1",">N1|x\ntca\n","seqinr");
        assertTrue(Files.readString(d.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertFalse(Files.readString(d.resolve("transcripts.tsv")).contains("EXACT"));
    }

    @Test void malformedRows() throws Exception {
        analyze(2,"a",">a\nA C\n","seqinr");
        analyze(2,"a",">a\n","seqinr");
        analyze(2,"a\na",">a\nAAA\n","seqinr");
        analyze(2,"a",">a|1\nAAA\n>a|2\nCCC\n","gencode");
        analyze(2,"a","ABC\n","seqinr");
        analyze(2,"a",">a\nAAA\n","invalid");
    }

    @Test void incomplete() throws Exception {
        call(2,"analyze");
        call(2,"support");
        call(3,"support","--measurements",dir.resolve("nothing").toString());
        call(3,"junctions","--ids",dir.resolve("absent").toString());
    }

    @Test void boundaries() throws Exception {
        Path counts=Files.writeString(dir.resolve("c.tsv"),"cohort\tgene\ttranscript\tjunction\treads\n"+
                "X\tG\tT\t1\t7\nX\tG\tT\t2\t8\nX\tG\tT\t3\t9\nX\tG\tT\t4\t11\n");
        Path d=call(0,"support","--measurements",counts.toString());
        assertTrue(Files.readAllLines(d.resolve("support.tsv")).get(1).endsWith("\tYes\tNo"));
    }

    @Test void noOverwrite() throws Exception {
        Path p=Files.writeString(dir.resolve("transcripts.tsv"),"keep");
        assertEquals(2,SeqinrCli.run(new String[]{"analyze","--out",dir.toString()},System.out,System.err));
        assertEquals("keep",Files.readString(p));
    }
}
