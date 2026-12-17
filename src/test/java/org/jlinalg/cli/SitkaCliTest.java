/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SitkaCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();
    static final String HEAD="cells,loci,tipInclusionProbabilities\n";
    final SitkaCli.Shape shape=new SitkaCli.Shape(Set.of("a","b"),Set.of("l","other"));
    int call(String... args) {
        var s=new PrintStream(output);
        return SitkaCli.run(args,s,s);
    }
    SitkaCli.Shape matrix(String rows) throws IOException {
        return SitkaCli.matrix(Files.writeString(dir.resolve("bin.csv"),HEAD+rows),true);
    }
    int convert(String input) throws IOException {
        Path p=Files.writeString(dir.resolve("x.csv"),input);
        return call("convert","--input",p.toString(),"--out",dir.resolve("out").toString());
    }
    @Test void help(){assertEquals(0,call("--help"));}
    @Test void action(){assertEquals(2,call("start"));}
    @Test void missingArgument(){assertEquals(2,call("convert"));}
    @Test void missingInput(){
        assertEquals(3,call("convert","--input",dir.resolve("missing.csv").toString(),"--out",dir.resolve("out").toString()));
        assertTrue(output.toString().contains("SKIP3"));
    }
    @Test void missingSoftware() throws Exception {
        matrix("a,l,0\nb,l,1\n");
        String path=dir.resolve("absent").toString();
        assertEquals(3,call("infer","--input",dir.resolve("bin.csv").toString(),"--profile","study","--java",path,
                "--lib",path,"--out",dir.resolve("out").toString()));
        assertFalse(Files.exists(dir.resolve("out/processed.newick")));
    }
    @Test void convertGaps() throws Exception {
        String raw="bin,y,z\nX_1_500000,1,1\n1_500001_1000000,5,0\n1_1_500000,2,0\n1_2000001_2500000,9,9\n";
        assertEquals(0,convert(raw),output.toString());
        assertEquals(List.of("cells,loci,tipInclusionProbabilities","y,1_1_500000,1","z,1_1_500000,0"),
                Files.readAllLines(dir.resolve("out/binary.csv")));
        assertTrue(output.toString().contains("Skipped 2"));
    }
    @Test void binOrientation() {
        assertThrows(IOException.class,()->SitkaCli.bin("Y_123_0",new int[0]));
        assertThrows(IOException.class,()->SitkaCli.bin("chr1_1_2",new int[0]));
    }
    @Test void rejectFraction() throws Exception {assertEquals(2,convert("b,a,c\n1_1_2,0.5,2\n1_500001_500002,1,2\n"));}
    @Test void noCrossChromosome() throws Exception {assertEquals(2,convert("b,a,c\n1_1_2,1,2\n2_500001_500002,1,2\n"));}
    @Test void overlap() throws Exception {assertEquals(2,convert("b,a,c\n1_1_999999,1,2\n1_500001_500002,1,2\n"));}
    @Test void missingLocus() {assertThrows(IOException.class,()->matrix("a,l,1\nb,l,1\na,r,0\n"));}
    @Test void duplicate() {assertThrows(IOException.class,()->matrix("a,l,0\nb,l,1\na,l,1\n"));}
    @Test void finiteAndBinary() {
        for (String x:List.of("NaN","0.3","2","-1"))
            assertThrows(IOException.class,()->matrix("a,l,0\nb,l,"+x+"\n"));
    }
    @Test void unambiguous() {assertThrows(IOException.class,()->matrix("cell_a,l,0\nb,l,1\na,r,0\nb,r,0\n"));}
    @Test void normalized() throws Exception {
        assertEquals(shape,matrix("cell_a,locus_l,0.0\ncell_a,locus_other,0\nb,locus_l,1\nb,locus_other,1.0\n"));
    }
    @Test void removeEmptyBranch() throws Exception {
        var r=SitkaCli.render(shape,"((locus_other)locus_l,cell_a,cell_b);");
        assertEquals("(a:1,b:1);",r.newick());
        assertEquals(0,r.retained());
    }
    @Test void keepUnary() throws Exception {
        var r=SitkaCli.render(shape,"(((cell_a)locus_l,cell_b)locus_other);");
        assertEquals("(((a:1)l:1,b:1)other:1);",r.newick());
        assertEquals(2,r.retained());
    }
    @Test void rejectBadTrees() {
        for (String t:List.of("((cell_a)locus_l,cell_b);","(cell_a,cell_a,locus_l,locus_other);",
                "(cell_a,cell_b,locus_l,locus_other,);","(cell_a,cell_b,locus_l,locus_other):5;",
                "(cell_a,cell_b,locus_l,locus_other,locus_other);","(cell_a,(cell_b)cell_b,locus_l,locus_other);"))
            assertThrows(IOException.class,()->SitkaCli.render(shape,t));
    }
    @Test void deepLocusChain() throws Exception {
        int n=12000;
        var markers=new HashSet<String>();
        var raw=new StringBuilder("(".repeat(n+1)).append("cell_a");
        for (int i=0;i<n;i++) {
            raw.append(")locus_").append(i);
            markers.add(String.valueOf(i));
        }
        raw.append(",cell_b);");
        assertEquals(n,SitkaCli.render(new SitkaCli.Shape(shape.cells(),markers),raw.toString()).retained());
    }
}
