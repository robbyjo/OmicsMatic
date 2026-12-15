/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GgdistOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return GgdistOriginal.run(args,stream,stream);
    }

    private Path fixture() throws IOException {
        return Files.writeString(temp.resolve("values.csv"),"group,value\na,1\na,2\nb,3\nb,5\n");
    }

    @Test void missingRscriptReportsActionableSkipWithoutAPlot() throws IOException {
        Path out = temp.resolve("skip");
        assertEquals(3,run("--input",fixture().toString(),"--rscript",temp.resolve("missing-R").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(out.resolve("plot.pdf")));
    }

    @Test void missingInputAndPrivateLibraryAreSkipped() throws IOException {
        assertEquals(3,run("--input",temp.resolve("absent.tsv").toString(),"--out",temp.resolve("missing").toString()));
        assertEquals(3,run("--input",fixture().toString(),"--ggdist-lib",temp.resolve("absent-lib").toString(),"--out",temp.resolve("lib").toString()));
    }

    @Test void validatesDistributionOptionsBeforeInvokingR() throws IOException {
        Path p = fixture();
        assertEquals(2,run("--input",p.toString(),"--lower","10","--upper","1","--out",temp.resolve("range").toString()));
        assertEquals(2,run("--input",p.toString(),"--stat","eye","--bin-width","2","--out",temp.resolve("bin").toString()));
        assertEquals(2,run("--input",p.toString(),"--orientation","round","--out",temp.resolve("orientation").toString()));
    }

    @Test void validatesSwarmSettings() throws IOException {
        Path p = fixture();
        assertEquals(2,run("--input",p.toString(),"--stat","swarm","--widths","0.9","--out",temp.resolve("no-intervals").toString()));
        assertEquals(2,run("--input",p.toString(),"--stat","histogram","--alpha","opacity","--out",temp.resolve("opacity").toString()));
        assertEquals(2,run("--input",p.toString(),"--limit-lower","21","--limit-upper","10","--out",temp.resolve("censor").toString()));
    }

    @Test void truncatedSwarmCannotPassReadback() throws IOException {
        Files.writeString(temp.resolve("runtime.tsv"),"key\tvalue\nggdist\t3.3.3\ngroups\t1\nobservations\t2\ndot_rows\t2\nlayer_rows\t2\n");
        Files.writeString(temp.resolve("dots.tsv"),"group\tx_npc\ty_npc\tposition\tbaseline_npc\tshape\tfontsize_pt\tcolour\nA\t0.2\t0.8\t10\t0.5\t16\t12\t#112233FF\n");
        assertThrows(IOException.class,() -> GgdistOriginal.verifyProducts(temp,0));
    }

    @Test void validatesDistinctWidths() {
        assertEquals(3,GgdistOriginal.widthCount("1,0.95,0.66"));
        for (String invalid : new String[]{"NaN","Infinity","0","0.5,0.50","0.56,","1.01"})
            assertThrows(IllegalArgumentException.class,() -> GgdistOriginal.widthCount(invalid));
    }

    @Test void missingOrWrongEditionCannotPassReadback() throws IOException {
        assertThrows(IOException.class,() -> GgdistOriginal.verifyProducts(temp,2));
        Files.writeString(temp.resolve("runtime.tsv"),"key\tvalue\nggdist\t3.3.2\n");
        assertThrows(IOException.class,() -> GgdistOriginal.verifyProducts(temp,2));
    }

    @Test void duplicateAndInvertedIntervalsAreRejected() throws IOException {
        Files.writeString(temp.resolve("runtime.tsv"),"key\tvalue\nggdist\t3.3.3\ngroups\t1\nobservations\t3\ninterval_rows\t2\nlayer_rows\t5\n");
        String header = "group\twidth\tmedian\tlower\tupper\n";
        Files.writeString(temp.resolve("intervals.tsv"),header + "A\t0.66\t1\t0\t2\nA\t0.66\t1\t0\t2\n");
        assertThrows(IOException.class,() -> GgdistOriginal.verifyProducts(temp,2));
        Files.writeString(temp.resolve("intervals.tsv"),header + "A\t0.66\t1\t0\t2\nA\t0.95\t1\t2\t3\n");
        assertThrows(IOException.class,() -> GgdistOriginal.verifyProducts(temp,2));
    }
}
