/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class PlotsrCliTest {
    @TempDir Path tmp;

    @Test void orderedPairsSelectionsAndUpstreamFlagsAreDistinct() {
        var request=PlotsrCli.parse(new String[]{"--sr","a file.out","--genomes","manifest.txt","--sr","b.out",
                "--chr","Chr4","--chr","Chr1","-s","-1","-v","-R","--itx","--out","result"});
        assertEquals(List.of("Chr4","Chr1"),request.chromosomes());
        assertEquals(List.of(Path.of("a file.out").toAbsolutePath(),Path.of("b.out").toAbsolutePath()),request.pairFiles());
        assertEquals("-1",request.options().get("s"));
        assertEquals("true",request.options().get("R"));
        assertFalse(request.bedpe());
        var bed=PlotsrCli.parse(new String[]{"--genomes","a","--bp","b","--out","new"});
        assertTrue(bed.bedpe());
        for (String[] invalid:List.of(new String[]{"--sr","other"},new String[]{"--rtr"},new String[]{"--chr","x","--reg","g:x:1-2"},
                new String[]{"--chr","x","--chrord","ordering"},new String[]{"--bp","--out"},new String[]{"--typo"})) {
            var options=new ArrayList<>(List.of("--genomes","a","--bp","b","--out","new")); options.addAll(Arrays.asList(invalid));
            assertThrows(IllegalArgumentException.class,()->PlotsrCli.parse(options.toArray(String[]::new)));
        }
    }

    @Test void nestedListsUseOriginalOrExplicitRootAndPreserveTags() throws Exception {
        Path manifestDir=Files.createDirectories(tmp.resolve("nested/list"));
        Path genome=Files.createDirectories(manifestDir.resolve("data")).resolve("genome A.len");
        Files.writeString(genome,"Chr1\t234\n");
        Path list=manifestDir.resolve("genome-list.txt");
        String original="# genomes\ndata/genome A.len\tA\tft:cl;lw:1.5\n";
        Files.writeString(list,original);
        var hashes=new LinkedHashMap<Path,String>();
        Path staged=tmp.resolve("genomes.tsv");
        assertEquals(1,PlotsrCli.stageList(list,staged,Map.of(),hashes));
        assertEquals(original,Files.readString(list)); assertEquals(Set.of(genome,list),hashes.keySet());
        assertEquals(List.of("# genomes",genome+"\tA\tft:cl;lw:1.5"),Files.readAllLines(staged));
        Path other=Files.createDirectories(tmp.resolve("explicit/data")).resolve("genome A.len");
        Files.writeString(other,"Chr1\t999\n");
        assertEquals(other,PlotsrCli.nestedPath(list,"data/genome A.len",Map.of("input-root",other.getParent().getParent().toString())));
        Path track=manifestDir.resolve("track-list.tsv");
        Files.writeString(track,"data/no such annotation\tGenes\tft:gff\n");
        assertThrows(NoSuchFileException.class,()->PlotsrCli.stageList(track,tmp.resolve("tracks.tsv"),Map.of(),hashes));
    }

    @Test void changedOrRemovedInputsAfterRenderingAreFailedChecks() throws Exception {
        Path file=tmp.resolve("alignment.syri.out");
        Files.writeString(file,"original");
        var saved=Map.of(file,FollowupSupport.hash(file));
        PlotsrCli.verifyInputs(saved);
        Files.writeString(file,"altered");
        assertTrue(assertThrows(IOException.class,()->PlotsrCli.verifyInputs(saved)).getMessage().contains("changed"));
        Files.delete(file);
        IOException failure=assertThrows(IOException.class,()->PlotsrCli.verifyInputs(saved));
        assertFalse(failure instanceof NoSuchFileException);
        assertTrue(failure.getMessage().contains("became unreadable"));
    }

    @Test void unavailableRuntimeAndMissingNestedInputsHaveRecoverableOutputsAndNoClobber() throws Exception {
        Path lengths=tmp.resolve("size data"); Files.writeString(lengths,"c1\t30000\n");
        Path list=tmp.resolve("genomes.txt"), pair=tmp.resolve("pair.bedpe");
        Files.writeString(list,"size data\tA\tft:cl\nsize data\tB\tft:cl\n");
        Files.writeString(pair,"c1\t1\t30000\tc1\t1\t30000\tSYN\n");
        var log=new ByteArrayOutputStream(); var stream=new PrintStream(log);
        Path result=tmp.resolve("run");
        String[] args={"render","--bp",pair.toString(),"--genomes",list.toString(),"--python",tmp.resolve("missing-python").toString(),"--out",result.toString()};
        assertEquals(3,PlotsrCli.run(args,stream,stream)); String warning=Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIP3")); assertTrue(warning.contains("--python")); assertFalse(Files.exists(result.resolve("plot.pdf")));
        assertFalse(Files.exists(result.resolve("work")));
        assertEquals(2,PlotsrCli.run(args,stream,stream)); assertEquals(warning,Files.readString(result.resolve("WARNINGS.md")));
        Files.writeString(list,"missing.chrlen\tA\tft:cl\nsize data\tB\tft:cl\n"); args[args.length-1]=tmp.resolve("other").toString();
        assertEquals(3,PlotsrCli.run(args,stream,stream));
        assertTrue(Files.readString(tmp.resolve("other/WARNINGS.md")).contains("missing.chrlen"));
        args[args.length-1]=tmp.resolve("bad").toString(); Files.writeString(list,"size data\tA\tft:cl\n");
        assertEquals(2,PlotsrCli.run(args,stream,stream)); assertTrue(Files.readString(tmp.resolve("bad/WARNINGS.md")).contains("one more genome"));
    }

    @Test void admittedFiguresMustMatchTheRequestedFilenameAndFileFormat() throws Exception {
        assertEquals("plot.pdf",PlotsrCli.outputName(Map.of())); assertEquals("chromosome A.svg",PlotsrCli.outputName(Map.of("filename","chromosome A.svg")));
        assertThrows(IllegalArgumentException.class,()->PlotsrCli.outputName(Map.of("filename","../outside.png")));
        assertThrows(IllegalArgumentException.class,()->PlotsrCli.outputName(Map.of("filename","a.png","format","pdf")));
        Path svg=tmp.resolve("out.svg");
        Files.writeString(svg,"<svg xmlns='http://www.w3.org/2000/svg'><path d='M0 0L5 1'/></svg>"); PlotsrCli.verifyFigure(svg);
        Files.writeString(svg,"<svg/>"); assertThrows(IOException.class,()->PlotsrCli.verifyFigure(svg));
        Path pdf=tmp.resolve("out.pdf"); Files.writeString(pdf,"%PDF-1.4\n   an incomplete example");
        assertThrows(IOException.class,()->PlotsrCli.verifyFigure(pdf));
        Path png=tmp.resolve("out.png");
        javax.imageio.ImageIO.write(new java.awt.image.BufferedImage(3,2,java.awt.image.BufferedImage.TYPE_INT_RGB),"png",png.toFile());
        PlotsrCli.verifyFigure(png); Files.write(png,Arrays.copyOf(Files.readAllBytes(png),24));
        assertThrows(IOException.class,()->PlotsrCli.verifyFigure(png));
    }
}
