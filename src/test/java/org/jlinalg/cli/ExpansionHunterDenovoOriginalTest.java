/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ExpansionHunterDenovoOriginalTest {
    @TempDir Path tmp;

    @Test void originalProfilePreservesSeparateCountChannelsAndFractionalDepth() throws Exception {
        Path p=tmp.resolve("profile.json");
        Files.writeString(p,"{\"ReadLength\":101,\"Depth\":7.25,\"ACG\":{\"RepeatUnit\":\"ACG\",\"AnchoredIrrCount\":7,\"IrrPairCount\":3,"+
                "\"RegionsWithIrrAnchors\":{\"20:10-15\":6,\"20:88-94\":1}}}");
        var got=ExpansionHunterDenovoOriginal.profile(p,true);
        assertEquals(101,got.length());assertEquals(7.25,got.depth());assertEquals(3,got.pairs());assertEquals(7,got.anchors());assertEquals(2,got.regions());
        Files.writeString(p,Files.readString(p).replace("\"AnchoredIrrCount\":7","\"AnchoredIrrCount\":8"));
        assertThrows(IOException.class,()->ExpansionHunterDenovoOriginal.profile(p,true));
        assertEquals(7,ExpansionHunterDenovoOriginal.profile(p,false).anchors());
    }

    @Test void profileWithoutIrrsIsAValidSourceOutcome() throws Exception {
        Path p=tmp.resolve("empty.json");Files.writeString(p,"{\"ReadLength\":150,\"Depth\":30}");
        var got=ExpansionHunterDenovoOriginal.profile(p,true);
        assertEquals(0,got.motifs());assertEquals(0,got.anchors());assertEquals(0,got.pairs());
        Files.writeString(p,"{\"ReadLength\":150,\"Depth\":0}");
        assertThrows(IOException.class,()->ExpansionHunterDenovoOriginal.profile(p,true));
    }

    @Test void mergeResolvesRelativePathsWithSpacesAndRejectsDuplicateIds() throws Exception {
        Path profile=Files.writeString(tmp.resolve("my measured sample.json"),"{}"),manifest=tmp.resolve("samples.tsv");
        String row="A\tcontrol\t"+profile.getFileName()+"\n";
        Files.writeString(manifest,"sample_id\tstatus\tpath\n"+row);
        var rows=ExpansionHunterDenovoOriginal.entries(manifest);
        assertEquals(profile.toAbsolutePath(),rows.get(0).path());assertEquals("control",rows.get(0).status());
        Files.writeString(manifest,row+row);assertThrows(IOException.class,()->ExpansionHunterDenovoOriginal.entries(manifest));
        Files.writeString(manifest,row.replace("control","unknown"));assertThrows(IOException.class,()->ExpansionHunterDenovoOriginal.entries(manifest));
    }

    @Test void missingHistoricalRuntimeSkipsWithRecovery() throws Exception {
        Path out=tmp.resolve("skip");var stderr=new ByteArrayOutputStream();
        int result=ExpansionHunterDenovoOriginal.run("original-profile",new String[]{"--executable",tmp.resolve("absent").toString(),"--out",out.toString()},System.out,new PrintStream(stderr));
        assertEquals(3,result);assertTrue(stderr.toString().contains("ExpansionHunterDenovo v0.9.0"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3."));assertFalse(Files.exists(out.resolve("original")));
    }
}
