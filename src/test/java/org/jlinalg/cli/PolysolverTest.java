/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.junit.jupiter.api.Assertions.*;

class PolysolverTest {
    @TempDir Path dir;
    private Path sam,prior,out;
    private static final String A="hla_a_01_01_01_01", A2="hla_a_02_01", B="hla_b_07_02", C="hla_c_07_01";
    private static final String HEADER="Allele\tCaucasian\tBlack\tAsian\n";

    private String pair(String name,String id) {
        return name+"\t99\t"+id+"\t1\t60\t2M\t=\t101\t102\tNN\tII\tMD:Z:2\n"
                +name+"\t147\t"+id+"\t101\t60\t2M\t=\t1\t-102\tNN\tII\tMD:Z:2\n";
    }

    @BeforeEach void setup() throws IOException {
        StringBuilder s=new StringBuilder("@HD\tVN:1.6\tSO:unsorted\n");
        for (String id:List.of(A,A2,B,C)) s.append("@SQ\tSN:").append(id).append("\tLN:600\n");
        sam=Files.writeString(dir.resolve("example.sam"),s+pair("a",A)+pair("b",B)+pair("c",C));
        prior=Files.writeString(dir.resolve("priors"),HEADER+"hla_a_01_01\t0\t0.2\t0.1\n"
                +A2+"\t0.2\t0\t0\n"+B+"\t0.1\t0.2\t0.1\n"+C+"\t0.1\t0.2\t0.1\n");
    }

    private String run(int expected,String... extra) throws IOException {
        out=dir.resolve("out"+UUID.randomUUID());
        List<String> args=new ArrayList<>(List.of("type","--alignments",sam.toString(),"--frequencies",
                prior.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        var bytes=new ByteArrayOutputStream();
        try (var s=new PrintStream(bytes)) {
            assertEquals(expected,PolysolverCli.run(args.toArray(String[]::new),s,s),bytes::toString);
        }
        if (expected!=0) assertFalse(Files.exists(out.resolve("scores.tsv")));
        return bytes.toString();
    }

    private String[] row(String id) throws IOException {
        return Files.readAllLines(out.resolve("scores.tsv")).stream().map(s->s.split("\t"))
                .filter(r->r[1].equals(id)).findFirst().orElseThrow();
    }

    private void modify(String key,String value) throws IOException {
        Files.writeString(sam,Files.readString(sam).replace(key,value));
    }

    @Test void unknownScreenAndSharedAllele() throws IOException {
        run(0);
        double x=4*(23+Math.log(1-1e-4));
        assertEquals(0,Double.parseDouble(row(A)[4]));
        assertEquals(x,Double.parseDouble(row(A)[5]),1e-11);
        assertEquals(x/2,Double.parseDouble(row(A)[6]),1e-11);
        assertEquals("HLA-A\t"+A+"\t"+A,Files.readAllLines(out.resolve("winners.hla.txt")).get(0));
    }

    @Test void knownPopulationPriorInEachPass() throws IOException {
        run(0,"--population","Asian");
        double x=4*(23+Math.log(1-1e-4));
        assertEquals(x+Math.log(.1),Double.parseDouble(row(A)[5]),1e-11);
        assertEquals(x/2+Math.log(.1),Double.parseDouble(row(A)[6]),1e-11);
        run(0,"--population","Caucasian");
        assertEquals("0",row(A)[2]);
        assertFalse(Files.exists(out.resolve("winners.hla.txt")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void qualityZeroAndMismatch() throws IOException {
        modify("II\tMD:Z:2","!I\tMD:Z:1A0");
        run(0);
        assertEquals(2*(23+Math.log(1e-4/3)),Double.parseDouble(row(A)[5]),1e-11);
    }

    @Test void histogramAndUnsharedAlternate() throws IOException {
        Files.writeString(sam,pair("d",A2),StandardOpenOption.APPEND);
        Path hist=Files.writeString(dir.resolve("hist"),"## metrics\ninsert_size\tcount\n102\t1\n103\t2\n");
        run(0,"--inserts",hist.toString());
        double x=4*(23+Math.log(1-1e-4));
        assertEquals(x-Math.log(3),Double.parseDouble(row(A)[5]),1e-11);
        assertEquals(x/2-Math.log(3),Double.parseDouble(row(A)[6]),1e-11);
        assertEquals(x,Double.parseDouble(row(A2)[6]),1e-11);
        assertEquals("HLA-A\t"+A+"\t"+A2,Files.readAllLines(out.resolve("winners.hla.txt")).get(0));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("tied scores"));
    }

    @Test void bamAndSamAgree() throws IOException {
        run(0);
        String scores=Files.readString(out.resolve("scores.tsv"));
        Path bam=dir.resolve("a.bam");
        try (var reader=SamReaderFactory.makeDefault().open(sam.toFile());
             var writer=new SAMFileWriterFactory().makeBAMWriter(reader.getFileHeader(),true,bam.toFile())) {
            reader.forEach(writer::addAlignment);
        }
        sam=bam;
        run(0);
        assertEquals(scores,Files.readString(out.resolve("scores.tsv")));
    }

    @Test void invalidPairsGiveNoWinnerFile() throws IOException {
        modify("\t2M\t","\t1M1I\t");
        Files.writeString(sam,pair("orphan",B).split("\n")[0]+"\n",StandardOpenOption.APPEND);
        run(0);
        assertFalse(Files.exists(out.resolve("winners.hla.txt")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 unmatched records and 3 unusable pairs"));
    }

    @Test void rejectInconsistentMdOrMates() throws IOException {
        modify("MD:Z:2","MD:Z:3");
        run(2);
        modify("MD:Z:3","MD:Z:2");
        modify("\t147\t","\t99\t");
        run(2);
    }

    @Test void badPriorsOrInserts() throws IOException {
        run(2,"--population","invalid");
        Path hist=Files.writeString(dir.resolve("hist"),"insert_size\tcount\n102\t0\n");
        run(2,"--inserts",hist.toString());
        Files.writeString(prior,HEADER+A2+"\tNaN\t0\t0\n");
        run(2);
        Files.writeString(prior,HEADER+(A2+"\t0.1\t0\t0\n").repeat(2));
        run(2);
    }

    @Test void orphanCannotConsumeNextAllelesMate() throws IOException {
        modify(pair("b",B),pair("b",A).split("\n")[0]+"\n"+pair("b",B));
        run(0);
        assertEquals("1",row(B)[3]);
        assertTrue(Files.exists(out.resolve("winners.hla.txt")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 unmatched"));
    }

    @Test void extremeLikelihoodIsFlagged() throws IOException {
        modify("II\tMD:Z:2","!~\tMD:Z:1A0");
        Files.writeString(prior,Files.readString(prior).replace("\t0.2\t0.1\n","\t0.2\t0.37732790577672\n"));
        run(0,"--population","Asian");
        assertTrue(Math.abs(Double.parseDouble(row(A)[5]))<1e-4);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("ignore exponents"));
    }

    @Test void skipAbsentInputs() throws IOException {
        prior=dir.resolve("missing");
        assertTrue(run(3).contains("SKIP3"));
    }
}
