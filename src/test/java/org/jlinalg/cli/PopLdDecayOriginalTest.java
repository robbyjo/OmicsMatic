/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PopLdDecayOriginalTest {
    @TempDir Path temp;

    @Test void requiresOriginalBinDirectoryAndPublishesActionableSkip() throws IOException {
        try (var sink=new PrintStream(java.io.OutputStream.nullOutputStream())) {
            assertEquals(3,PopLdDecayOriginal.run(new String[]{"stats-original","--runtime-version","3.41","--out",temp.resolve("out").toString()},sink,sink));
            assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("--runtime-dir"));
            assertFalse(Files.exists(temp.resolve("out/result.stat.gz")));
        }
    }

    @Test void wrongEditionFailsClearly() throws IOException {
        try (var sink=new PrintStream(java.io.OutputStream.nullOutputStream())) {
            assertEquals(2,PopLdDecayOriginal.run(new String[]{"plot-one-original","--runtime-version","3.45","--out",temp.resolve("out").toString()},sink,sink));
            assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("--runtime-version"));
        }
    }

    @Test void literalUniqueGroupLabelsCannotCollideWithPlotFiles() {
        assertTrue(PopLdDecayOriginal.groupAllowed("Cultivar_12"));
        for (String label:new String[]{"png","pdf","r","bin","a b","Group-A","3wheat"})
            assertFalse(PopLdDecayOriginal.groupAllowed(label));
    }

    @Test void onlyAdmitsRequestedSamplesAvailableInTheVcf() throws IOException {
        Path vcf=temp.resolve("calls.vcf"), subset=temp.resolve("sub.txt");
        Files.writeString(vcf,"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tXA\tXB\tXC\tXD\n");
        Files.writeString(subset,"XD XC\nXB\n");
        assertEquals(java.util.List.of("XD","XC","XB"),PopLdDecayOriginal.samples(vcf,subset));
        Files.writeString(subset,"XD XC XE\n");
        assertThrows(IOException.class,()->PopLdDecayOriginal.samples(vcf,subset));
        Files.writeString(subset,"XD XC XC\n");
        assertThrows(IOException.class,()->PopLdDecayOriginal.samples(vcf,subset));
    }

    @Test void checksRealOutputTypesBeforePlotting() throws IOException {
        Path table=temp.resolve("table.stat");
        Files.writeString(table,"#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs\n40\t0.5\tNA\t1.5\tNA\t3\n");
        PopLdDecayOriginal.checkStat(table,false,"MeanBin");
        assertThrows(IOException.class,()->PopLdDecayOriginal.checkStat(table,false,"HW"));
        Files.writeString(table,"#Dist\tR^2\tR^2_count\n#2SampleSize\t60\n41\t0.50\t3\n");
        PopLdDecayOriginal.checkStat(table,false,"MedianBin");
        assertThrows(IOException.class,()->PopLdDecayOriginal.checkStat(table,true,"MeanBin"));
        Files.writeString(table,"#Dist\tR^2\tR^2_count\n#2SampleSize\tundefined\n41\t0.50\t3\n");
        assertThrows(IOException.class,()->PopLdDecayOriginal.checkStat(table,false,"MedianBin"));
    }
}
