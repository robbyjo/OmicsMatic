/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CaviarCliTest {
    @TempDir Path dir;
    private Path file(String name,String text) throws IOException {
        Path p=dir.resolve(name);Files.createDirectories(p.getParent());return Files.writeString(p,text);
    }
    private int run(String... args) {
        var stream=new PrintStream(new ByteArrayOutputStream());return CaviarCli.run(args,stream,stream);
    }
    @Test void helpExposesOriginalAndNative() {
        var bytes=new ByteArrayOutputStream();var stream=new PrintStream(bytes);
        assertEquals(0,CaviarCli.run(new String[]{"--help"},stream,stream));
        assertTrue(bytes.toString().contains("caviar original"));assertTrue(bytes.toString().contains("caviar finemap"));
    }
    @Test void p104FiltersZeroZWithBothLdAxesAndAcceptsThresholdEquality() throws IOException {
        Path z=file("z","rsid z\nv1 2\nv2 0\nv3 -1\n"), ld=file("ld","rsid v1 v2 v3\nv1 1 0.1 -0.2\nv2 0.1 1 0.3\nv3 -0.2 0.3 1\n");
        var notes=new ArrayList<String>();
        var locus=CaviarInputs.read(Map.of("z",z.toString(),"ld",ld.toString(),"alignment","ids","profile","p104"),dir.resolve("a"),notes);
        assertEquals(List.of("v1","v3"),locus.axis().stream().map(FinemapTables.Variant::rsid).toList());
        assertEquals("1\t-0.2\n-0.2\t1\n",Files.readString(locus.ld()).replace("\r\n","\n"));
        assertTrue(notes.stream().anyMatch(s->s.contains("1 zero-Z")));
        Files.writeString(z,"v1 1.99\nv2 0\nv3 -1\n");
        assertThrows(NoSuchFileException.class,()->CaviarInputs.read(Map.of("z",z.toString(),"ld",ld.toString(),"alignment","ids","profile","p104"),dir.resolve("b"),notes));
    }
    @Test void invalidAxisFailsAndMissingDataSkipsWithoutOverwriting() throws IOException {
        Path z=file("z","a 3\nb 1\n"),ld=file("ld","rsid a b\nb 1 0\na 0 1\n");Path out=dir.resolve("bad");
        assertEquals(2,run("original","--z",z.toString(),"--ld",ld.toString(),"--alignment","ids","--out",out.toString()));
        String warning=Files.readString(out.resolve("WARNINGS.md"));assertTrue(warning.contains("LD column order"));
        assertEquals(2,run("original","--out",out.toString()));assertEquals(warning,Files.readString(out.resolve("WARNINGS.md")));
        Path skip=dir.resolve("skip");
        assertEquals(3,run("original","--z",z.toString(),"--ld",dir.resolve("absent").toString(),"--alignment","raw","--out",skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("SKIP3"));assertFalse(Files.exists(skip.resolve("posterior.tsv")));
    }
    @Test void bothHeaderStylesAndIncoherentZeroExitHistogram() throws IOException {
        Path out=Files.createDirectory(dir.resolve("run"));
        file("run/original/caviar_set","a\n");file("run/original/caviar_hist",".5 .5 ");file("run/original/caviar.log","1.5\n");
        String values="a\t0.6\t0.3\nb\t0.4\t0.2\n";
        for (String header:List.of("","SNP_ID\tProb_in_pCausalSet\tCausal_Post._Prob.\n")) {
            file("run/original/caviar_post",header+values);
            CaviarOriginalResults.summarize(out,List.of("a","b"),1,.58,.01,new ArrayList<>());
            assertEquals(List.of("rsid","a"),Files.readAllLines(out.resolve("credible-set.tsv")));
        }
        file("run/original/caviar_hist",".25 .5");
        assertThrows(IOException.class,()->CaviarOriginalResults.summarize(out,List.of("a","b"),1,.58,.01,new ArrayList<>()));
    }
    @Test void originalCounterOverflowIsReportedBeforeLaunching() throws IOException {
        CaviarOriginal.checkCounter(100,3);
        assertThrows(IOException.class,()->CaviarOriginal.checkCounter(1000,7));
    }
    @Test void p104PairConversionMatchesPerlLayoutAndFinalScoreLookup() throws IOException {
        Path z=file("scores","z 1\nx 0\ny 2\nz -2.2\na .5\n");
        Path pairs=file("pairs","CHR_A BP_A SNP_A CHR_B BP_B SNP_B R\n19 23 z 19 19 y -0.13\n19 19 y 19 11 a .40\n19 23 z 19 11 a 0.25\n19 6 x 19 19 y .3\n");
        var dest=dir.resolve("sorted");
        assertEquals(0,run("prepare-ld","--z",z.toString(),"--ld-pairs",pairs.toString(),"--out",dest.toString()));
        assertEquals("\ta\ty\tz\t\na\t1\t.40\t0.25\t\ny\t.40\t1\t-0.13\t\nz\t0.25\t-0.13\t1\t\n",Files.readString(dest.resolve("source-labelled.tsv")));
        assertEquals("a\t.5\ny\t2\nz\t-2.2\n",Files.readString(dest.resolve("locus.z")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("last-row"));
    }
    @Test void missingPairsFailAndIneligibleLocusSkips() throws IOException {
        Path z=file("z","a 4\nb 1\nc 3\n");
        Path p=file("p","CHR_A BP_A SNP_A CHR_B BP_B SNP_B R\n1 1 a 1 2 b .2\n1 2 b 1 3 c -.2\n");
        Path dest=dir.resolve("incomplete");
        assertEquals(2,run("prepare-ld","--z",z.toString(),"--ld-pairs",p.toString(),"--out",dest.toString()));
        assertFalse(Files.exists(dest.resolve("locus.ld")));
        Files.writeString(z,"a 1\nb -1\n");
        assertEquals(3,run("prepare-ld","--z",z.toString(),"--ld-pairs",p.toString(),"--out",dir.resolve("low").toString()));
    }
}
