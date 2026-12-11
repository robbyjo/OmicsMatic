/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BclConvertDemultiplexTest {
    @TempDir Path dir;

    private Path fixture() throws Exception {
        var original = new BclFastqCliTest();
        original.dir=dir;
        return original.fixture();
    }

    private Path sheet(String name, String settings, String data) throws Exception {
        return Files.writeString(dir.resolve(name), "[Header]\nFileFormatVersion,2\n[Reads]\nRead1Cycles,2\nIndex1Cycles,3\n"
                + "Index2Cycles,3\nRead2Cycles,2\n[BCLConvert_Settings]\n" + settings + "[BCLConvert_Data]\n"
                + "Lane,Sample_ID,index,index2\n" + data);
    }

    private int run(Path run,Path sheet,String output,String... options) {
        var args=new ArrayList<>(List.of("demultiplex","--run-folder", run.toString(),"--sample-sheet",sheet.toString(),
                "--out",dir.resolve(output).toString(),"--no-config","--no-log"));
        args.addAll(List.of(options));
        return BclConvertCli.run(args.toArray(String[]::new),System.out,System.err);
    }

    private String fastq(String output,String file) throws Exception {
        try (var input=new GZIPInputStream(Files.newInputStream(dir.resolve(output).resolve("results").resolve(file)))) {
            return new String(input.readAllBytes(),java.nio.charset.StandardCharsets.US_ASCII);
        }
    }

    @Test void clippedTemplatesAndAsymmetricDualIndexRouting() throws Exception {
        Path root=fixture();
        Path source=sheet("sheet.csv","OverrideCycles,N1Y1;I3;I3;Y1N1\nBarcodeMismatchesIndex1,1\n"
                +"BarcodeMismatchesIndex2,0\n","1,A,AAA,CCC\n1,B,CCC,TTT\n");
        assertEquals(0,run(root,source,"asymmetric","--i5-orientation","reverse-complement"));
        assertEquals("@INST:9:FC:1:1101:1260:1040 2:N:0:AAA+GGG\nN\n+\n#\n",
                fastq("asymmetric","A_S1_L001_R2_001.fastq.gz"));
        String undetermined=fastq("asymmetric","Undetermined_S0_L001_R1_001.fastq.gz");
        assertTrue(undetermined.contains("1:N:0:AAT+GGA\nT\n+\n?\n"));
        assertTrue(Files.readString(dir.resolve("asymmetric/cycle-plan.tsv")).contains("1\ttemplate\t2\t2\t2"));
        Files.writeString(source,Files.readString(source).replace("BarcodeMismatchesIndex2,0","BarcodeMismatchesIndex2,1"));
        assertEquals(0,run(root,source,"both","--i5-orientation","reverse-complement"));
        assertTrue(fastq("both","A_S1_L001_R2_001.fastq.gz").contains("AAT+GGA\nC\n+\n?\n"));
    }

    @Test void clippedIndexesRetainPhysicalReadPositions() throws Exception {
        Path root=fixture();
        Path source=sheet("clip.csv","OverrideCycles,Y2;N1I2;I2N1;Y2\nBarcodeMismatchesIndex1,0\n"
                +"BarcodeMismatchesIndex2,0\n","1,A,AA,GG\n1,B,CC,AA\n");
        assertEquals(0,run(root,source,"clipped","--i5-orientation","sequenced"));
        assertTrue(fastq("clipped","A_S1_L001_R1_001.fastq.gz").contains("1:N:0:AA+GG\nAC\n+\n??\n"));
        assertTrue(fastq("clipped","B_S2_L001_R1_001.fastq.gz").contains("1:N:0:CC+AA\nTT\n"));
    }

    @Test void ambiguousBarcodeNeighborhoodsFailBeforePublication() throws Exception {
        Path root=fixture();
        Path source=sheet("ambiguous.csv","BarcodeMismatchesIndex1,1\nBarcodeMismatchesIndex2,0\n",
                "1,A,AAA,GGG\n1,B,AAC,GGG\n");
        assertEquals(2,run(root,source,"bad","--i5-orientation","sequenced"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("collision"));
        assertFalse(Files.exists(dir.resolve("bad/results")));
    }

    @Test void unknownSettingsAndInvalidMaskReportActions() throws Exception {
        Path root=fixture();
        Path source=sheet("other.csv","AdapterRead1,ACG\n","1,A,AAA,GGG\n");
        assertEquals(2,run(root,source,"adapter","--i5-orientation","sequenced"));
        assertTrue(Files.readString(dir.resolve("adapter/WARNINGS.md")).contains("AdapterRead1"));
        Files.writeString(source,Files.readString(source).replace("AdapterRead1,ACG","OverrideCycles,Y2;I4;I3;Y2"));
        assertEquals(2,run(root,source,"mask","--i5-orientation","sequenced"));
        assertFalse(Files.exists(dir.resolve("mask/results")));
    }

    @Test void v1SheetUsesOriginalDataAndChecksDeclaredCycles() throws Exception {
        Path root=fixture();
        Path csv=Files.writeString(dir.resolve("v1.csv"),"[Reads]\n2\n2\n[Settings]\nBarcodeMismatchesIndex1,0\n"
                +"BarcodeMismatchesIndex2,0\n[Data]\nSample_ID,index,index2\nA,AAA,CCC\n");
        assertEquals(0,run(root,csv,"v1","--i5-orientation","reverse-complement"));
        assertTrue(fastq("v1","A_S1_L001_R1_001.fastq.gz").contains("AAA+GGG"));
        Files.writeString(csv,Files.readString(csv).replace("[Reads]\n2","[Reads]\n1"));
        assertEquals(2,run(root,csv,"v1-wrong","--i5-orientation","reverse-complement"));
    }

    @Test void unsupportedCbclReturnsActionableSkip() throws Exception {
        Path root=fixture();
        Files.write(root.resolve("Data/Intensities/BaseCalls/L001/C1.1/L001_1.cbcl"),new byte[]{1});
        Path csv=sheet("v2.csv","","1,A,AAA,CCC\n");
        assertEquals(3,run(root,csv,"unsupported","--i5-orientation","reverse-complement"));
        assertTrue(Files.readString(dir.resolve("unsupported/WARNINGS.md")).contains("for CBCL"));
        assertFalse(Files.exists(dir.resolve("unsupported/results")));
    }

    @Test void dispatchHelpAndMissingRunHaveConsistentStatus() throws Exception {
        try (var out=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(0,BclConvertCli.run(new String[]{"demultiplex","--help","--no-config","--no-log"},out,out));
            assertEquals(2,BclConvertCli.run(new String[]{"absent"},out,out));
        }
        assertEquals(3,run(dir.resolve("missing"),dir.resolve("s.csv"),"skipped"));
        assertFalse(Files.exists(dir.resolve("skipped/results")));
    }
}
