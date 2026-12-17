/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FlowPlotsCliTest {
    @TempDir Path tmp;
    static final String DATA="id\tsource\ttarget\tweight\nq\tA\tB\t1\n";

    Path command(int code,String mode,String data,String... flags) throws IOException {
        var dir=Files.createTempDirectory(tmp,"cmd");
        var a=dir.resolve("a.tsv");
        if (data!=null) Files.writeString(a,data);
        var output=dir.resolve("out");
        var args=new ArrayList<>(List.of(mode,"--input",a.toString(),"--out",output.toString()));
        args.addAll(List.of(flags));
        var buf=new ByteArrayOutputStream();
        try (var log=new PrintStream(buf)) {
            assertEquals(code,FlowPlotsCli.run(args.toArray(String[]::new),log,log),buf::toString);
        }
        if (code!=0) {
            String tag=code==3?"SKIP3":"FAIL2";
            assertTrue(buf.toString().contains(tag));
            if (Files.exists(output)) {
                assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
                try (var list=Files.list(output)) {
                    assertTrue(list.noneMatch(p->p.toString().endsWith(".svg") || p.toString().endsWith(".tsv")));
                }
            }
        } else assertTrue(Files.isRegularFile(output.resolve("plot.svg")));
        return output;
    }

    @Test void missingInputIsSkipped() throws Exception {
        for (String mode:List.of("links","alluvial","chord","circos")) command(3,mode,null);
        command(3,"links",DATA,"--sectors",tmp.resolve("missing").toString());
    }
    @Test void optionsAreModeSpecific() throws Exception {
        command(2,"links",DATA);
        command(2,"other",DATA);
        command(2,"chord",DATA,"--stages","source,target");
        command(2,"alluvial",DATA,"--gap","1");
        command(2,"alluvial",DATA);
    }
    @Test void validatesWeightsAndGaps() throws Exception {
        for (String weight:List.of("-1","0","NaN","Infinity")) command(2,"chord",DATA.replace("1",weight));
        command(2,"chord",DATA+"q\tA\tC\t1\n");
        command(2,"chord",DATA,"--gap","-1");
        command(2,"chord",DATA,"--big-gap","180");
        command(2,"chord",DATA,"--sort","ignore");
        command(2,"chord",DATA.replace("B","A"));
        command(2,"chord",DATA+"r\tA\tB\t1E-30\n");
    }
    @Test void mismatchedBounds() throws Exception {
        String table="id\tsource\tstart1\tend1\ttarget\tstart2\tend2\nk\tA\t0\t3\tB\t3\t4\n";
        var sectors=Files.writeString(tmp.resolve("bounds.tsv"),"sector\tstart\tend\nA\t0\t3\nB\t0\t4\n");
        command(0,"links",table,"--sectors",sectors.toString());
        command(2,"links",table.replace("A","C"),"--sectors",sectors.toString());
        command(2,"links",table.replace("3\t4","3\t5"),"--sectors",sectors.toString());
        command(2,"links",table.replace("3\t4","3\t1"),"--sectors",sectors.toString());
        Files.writeString(sectors,"A\t0\t5\n",StandardOpenOption.APPEND);
        command(2,"links",table,"--sectors",sectors.toString());
    }
    @Test void circosPairsAndOptionalStyling() throws Exception {
        var k=Files.writeString(tmp.resolve("k"),"# bounds\nchr - x X 0 12 blue\nband x 1 a 2 3 gpos\nchr - y Y 2 9 red\n");
        String pair="a x 0 3 color=red\na y 3 6 z=2\n";
        Path p=command(0,"circos",pair+"x 0 1 y 4 5\n","--sectors",k.toString());
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("1 bands and 2 style"));
        assertEquals(3,Files.readAllLines(p.resolve("links.tsv")).size());
        for (String bad:List.of("x 0 2 y 1 4","a x 0 2",pair.replace("a y","b y"),pair+pair,"x 1 2 y 2 5 bad"))
            command(2,"circos",bad,"--sectors",k.toString());
    }
}
