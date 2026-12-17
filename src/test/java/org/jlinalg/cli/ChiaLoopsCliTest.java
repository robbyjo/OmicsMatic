/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class ChiaLoopsCliTest {
    @TempDir Path dir;
    static final String HEADER="id\tcount\tleft\tright\ttotal\texpected\texpected_left\texpected_right\texpected_total\n";
    static final String ONE="chr1 0 2 chr1 8000 8002 3\n";
    static final String ROW="r\t2\t3\t4\t10\t1\t4\t5\t10\n";
    private Path run(int expected,String mode,String data,String...more) throws IOException {
        var input=dir.resolve("input");
        var output=dir.resolve("output");
        if (data!=null) Files.writeString(input,data);
        var args=new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",output.toString()));
        args.addAll(Arrays.asList(more));
        var log=new ByteArrayOutputStream();
        try (var s=new PrintStream(log)) {
            assertEquals(expected,ChiaLoopsCli.run(args.toArray(String[]::new),s,s),log::toString);
        }
        if (expected!=0) {
            assertTrue(log.toString().contains(expected==2?"FAIL2":"SKIP3"));
            assertFalse(Files.exists(output.resolve("scores.tsv")));
            assertFalse(Files.exists(output.resolve("consensus.bedpe")));
            assertFalse(Files.exists(output.resolve("contacts.bedpe")));
        }
        return output;
    }

    @Test void centralAndBiased() throws IOException {
        // For two draws among ten with three marked, weights for 0, 1 and 2 are 21, 21w and 3w^2.
        assertEquals(3.0/45,ChiaLoopsCli.tail(2,3,2,10,1),1e-15);
        assertEquals(54.0/75,ChiaLoopsCli.tail(1,3,2,10,2),1e-15);
        assertEquals(1,ChiaLoopsCli.tail(3,5,8,10,1.2));
        assertEquals(1,ChiaLoopsCli.tail(0,0,0,10,1.2));
        assertThrows(IOException.class,()->ChiaLoopsCli.tail(2,1,3,10,2));
    }

    @Test void tinyTailAndSymmetry() throws IOException {
        double p=ChiaLoopsCli.tail(20,30,40,10000,.75);
        assertTrue(p>0 && p<1e-30);
        assertEquals(p,ChiaLoopsCli.tail(20,40,30,10000,.75),p*1e-13);
    }

    @Test void floorAndDegeneracy() throws IOException {
        Path out=run(0,"score",HEADER+ROW+"zero\t0\t1\t1\t6\t0\t2\t2\t6\n"+"singular\t1\t2\t3\t8\t1\t1\t3\t8\n");
        var rows=Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals(4,rows.size());
        assertEquals("1.0",rows.get(1).split("\t")[1]);
        assertEquals("zero\t0.1\t1.0\tfloor",rows.get(2));
        assertEquals("singular\tNA\t1\tdegenerate",rows.get(3));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("degenerate"));
    }

    @Test void gridsExplicit() throws IOException {
        var paired=ChiaLoopsCli.grid("paired");
        var full=ChiaLoopsCli.grid("factorial");
        assertEquals(6,paired.size());
        assertEquals(12,new HashSet<>(full).size());
        assertTrue(full.containsAll(paired));
        assertTrue(paired.stream().allMatch(s->s.cutoff()==s.refinement()));
        assertThrows(IOException.class,()->ChiaLoopsCli.grid("auto"));
    }

    @Test void upstreamDiagnostics() throws IOException {
        String diag="# Masking P-value cutoff: 0.0002584. FDR<=0.00808741\r\n# Refined P-value cutoff: 0.00872992. FDR<=0.0996906";
        assertEquals(.00872992,ChiaLoopsCli.threshold(diag,"Refined"));
        assertEquals(.0002584,ChiaLoopsCli.threshold(diag,"Masking"));
        assertThrows(IOException.class,()->ChiaLoopsCli.threshold("","Refined"));
        assertThrows(IOException.class,()->ChiaLoopsCli.threshold(diag+"\n"+diag,"Refined"));
        assertThrows(IllegalArgumentException.class,()->ChiaLoopsCli.threshold(diag.replace("0.00872992","NaN"),"Refined"));
    }

    @Test void exactCoordinates() throws IOException {
        var set=ChiaLoopsCli.grid("paired").get(0);
        var contacts=ChiaLoopsCli.prepare(Files.writeString(dir.resolve("in"),ONE),dir.resolve("norm"));
        Path path=Files.writeString(dir.resolve("calls"),ONE.replace(" 3\n"," 0.002\n"));
        assertEquals(1,ChiaLoopsCli.readCalls(path,contacts,set).size());
        Files.writeString(path,Files.readString(path).repeat(2));
        assertThrows(IOException.class,()->ChiaLoopsCli.readCalls(path,contacts,set));
        Files.writeString(path,"chr1 0 2 chr1 8000 8003 0.002\n");
        assertThrows(IOException.class,()->ChiaLoopsCli.readCalls(path,contacts,set));
        Files.writeString(path,"");
        assertTrue(ChiaLoopsCli.readCalls(path,contacts,set).isEmpty());
    }

    @ParameterizedTest @ValueSource(strings={"","a\t0\t1\t2\t3\t1\t0\t2\t3","a\t5\t4\t5\t10\t1\t2\t2\t4",
            "b\t1\t3\t4\t5\t1\t2\t2\t4","a\t1\t3\t4\t10\tNaN\t2\t2\t4"})
    void invalidScore(String row) throws IOException {run(2,"score",HEADER+row);}
    @Test void repeatedScore() throws IOException {run(2,"score",HEADER+ROW+ROW);}
    @Test void missingInput() throws IOException {run(3,"score",null);}
    @Test void missingProgram() throws IOException {run(3,"call",ONE,"--grid","paired");}
    @Test void missingExecutable() throws IOException {run(3,"call",ONE,"--grid","paired","--program",dir.resolve("absent").toString());}
    @ParameterizedTest @ValueSource(strings={"","bad",ONE+ONE,"chr1 0 2 chr2 8000 8002 2","chr1 9000 9002 chr1 0 2 2",
            "chr1 0 2 chr1 8000 8002 0","chr1 -1 2 chr1 8000 8002 2",ONE+"chr1 1 2 chr1 9000 9002 3"})
    void invalidContact(String row) throws IOException {run(2,"call",row,"--grid","paired");}
}
