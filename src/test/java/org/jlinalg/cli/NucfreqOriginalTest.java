/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NucfreqOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return NucfreqCli.run(args, stream, stream);
    }

    @Test void unavailableBamAndPythonAreActionableSkips() throws IOException {
        Path missing = temp.resolve("no-bam");
        assertEquals(3, run("original", "--out", missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("BAM"));
        Path file = Files.write(temp.resolve("sample.bam"), new byte[]{1});
        Path out = temp.resolve("no python");
        assertEquals(3, run("original", "--input", file.toString(), "--python",
                temp.resolve("no such python").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("executable"));
        assertFalse(Files.exists(out.resolve("discordant.bed")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void passesContigsInRequestedOrderAndPreservesZeroThreshold() {
        var args = NucfreqOriginal.arguments(Map.of("regions","mat:10-21,pat:0-2",
                "zerostart","true","minobed","0","freey","false"), Map.of());
        assertEquals(List.of("--zerostart","--minobed","0","--regions","mat:10-21","pat:0-2"),args);
        for (var invalid : List.of(Map.of("regions","mat:10-21,"),Map.of("minobed","-1"),
                Map.of("width","0"),Map.of("legend","yes"),Map.of("dpi","NaN")))
            assertThrows(IllegalArgumentException.class, () -> NucfreqOriginal.arguments(invalid, Map.of()));
    }

    @Test void acceptsIdenticalBedEndpointsAndAnEmptyDiscordanceReport() throws IOException {
        Path table = temp.resolve("discordant.bed");
        String header = "#contig\tstart\tend\tfirst\tsecond\n";
        Files.writeString(table,header);
        assertEquals(0,NucfreqOriginal.verifyBed(table,2));
        Files.writeString(table,header+"c\t0\t0\t5\t2\nc\t0\t0\t5\t2\n");
        assertEquals(2,NucfreqOriginal.verifyBed(table,2));
        for (String row : List.of("c\t0\t1\t5\t2","c\t0\t0\t1\t2","c\t0\t0\t4\t1","c\t.\t.\t5\t2")) {
            Files.writeString(table,header+row+"\n");
            assertThrows(IOException.class, () -> NucfreqOriginal.verifyBed(table,2));
        }
    }

    @Test void validatesPngAndCatchesTruncatedResults() throws IOException {
        Path plot = temp.resolve("plot.png");
        ImageIO.write(new BufferedImage(2,2,BufferedImage.TYPE_INT_RGB),"png",plot.toFile());
        NucfreqOriginal.verifyFigure(plot,"png");
        byte[] bytes = Files.readAllBytes(plot);
        Files.write(plot,java.util.Arrays.copyOf(bytes,bytes.length-4));
        assertThrows(IOException.class, () -> NucfreqOriginal.verifyFigure(plot,"png"));
        assertThrows(IOException.class, () -> NucfreqOriginal.verifyFigure(temp.resolve("absent"),"svg"));
    }

    @Test void existingDestinationAndInvalidFormatPreserveInputs() throws IOException {
        Path file = Files.writeString(temp.resolve("input"),"preserve");
        assertEquals(2,run("original","--input",file.toString(),"--out",temp.toString()));
        Path out=temp.resolve("invalid");
        assertEquals(2,run("original","--input",file.toString(),"--format","eps","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--format"));
        assertEquals("preserve",Files.readString(file));
    }
}
