/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class WashuProjectionTest {
    @TempDir Path root;

    private int run(String op,String... options) {
        var args=new ArrayList<>(List.of("washu",op));args.addAll(List.of(options));
        return JLinAlgCli.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void fineModeUsesTargetGapsAndReverseComplementCoordinates() throws IOException {
        Path file=root.resolve("hg38_rheMac10.bed");
        // The queried primary bases are C and G. The insertion following G is inside the clipped segment.
        String seq="targetseq:'A-CG-T',queryseq:'TG-GCA'";
        Files.writeString(file,"chr1\t10\t14\tid:'plus',genomealign:{chr:'chr2',start:20,stop:25,strand:'+',"+seq+"}\n"
            +"chr1\t10\t14\tid:'minus',genomealign:{chr:'chr3',start:90,stop:95,strand:'-',"+seq+"}\n");
        Path out=root.resolve("fine");
        assertEquals(0,run("align-region","--genome","hg38","--query-genome","rheMac10","--region","chr1:12-13","--alignment",
            file.toString(),"--out",out.toString()));
        var rows=Files.readAllLines(out.resolve("fine.tsv"));
        assertEquals("plus\tchr1\t11\t13\tchr2\t22\t24\t+\t2\t5\tCG-\t-GC",rows.get(1));
        assertEquals("minus\tchr1\t11\t13\tchr3\t91\t93\t-\t2\t5\tCG-\t-GC",rows.get(2));
        Path coarse=root.resolve("rough");
        assertEquals(0,run("align-region","--genome","hg38","--query-genome","rheMac10","--region","chr1:12-13",
            "--mode","rough","--alignment",file.toString(),"--out",coarse.toString()));
        assertTrue(Files.readAllLines(coarse.resolve("alignments.tsv")).get(1).contains("\t21\t23\t+\trough\t"));
        assertFalse(Files.exists(coarse.resolve("fine.tsv")));
    }

    @Test void exactTenBasesPerPixelUsesRoughModeAndFineWithoutSequenceReportsAction() throws IOException {
        Path f=Files.writeString(root.resolve("axis.bed"),"chr1\t1\t21\tid:7,genomealign:{chr:'chrR',start:100,stop:115,strand:'-'}\n");
        Path out=root.resolve("rough");
        assertEquals(0,run("align-region","--genome","hg38","--query-genome","mm10","--region","chr1:2-21",
            "--width","2","--alignment",f.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("alignments.tsv")).contains("\t95\t115\t-\trough\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("beyond the source query block"));
        Path fail=root.resolve("fine");
        assertEquals(2,run("align-region","--genome","hg38","--query-genome","mm10","--region","chr1:2-21",
            "--mode","fine","--alignment",f.toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("alignments.tsv")));assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("sequence-bearing"));
    }

    @Test void unsortedInputYieldsPortableBinnedIndexAndIdenticalQueriesIncludingDuplicateFeatures() throws Exception {
        Path p=Files.writeString(root.resolve("states.bed"),"track name=source\nchr2\t5\t9\tD\nchr1\t2\t7\tB\nchr1\t0\t3\tA\nchr1\t2\t7\tB\n");
        Path out=root.resolve("prepared");
        assertEquals(0,run("prepare-hub","--genome","GRCh38","--bed",p.toString(),"--name","data","--out",out.toString()));
        assertTrue(Files.isRegularFile(out.resolve("track-001.bed.gz.tbi")));
        try(var index=new TabixReader(out.resolve("track-001.bed.gz").toString())) {
            var it=index.query("chr1",2,3);
            assertEquals("chr1\t0\t3\tA",it.next());assertEquals("chr1\t2\t7\tB",it.next());assertEquals("chr1\t2\t7\tB",it.next());assertNull(it.next());
        }
        Path a=root.resolve("a"),b=root.resolve("b");
        assertEquals(0,run("states","--genome","hg38","--bed",p.toString(),"--name","data","--region","chr1:3-3","--out",a.toString()));
        assertEquals(0,run("states","--genome","hg38","--tracks",out.resolve("hub.config.json").toString(),"--region","chr1:3-3","--out",b.toString()));
        assertEquals(-1,Files.mismatch(a.resolve("states.tsv"),b.resolve("states.tsv")));
        assertEquals(-1,Files.mismatch(a.resolve("coverage.tsv"),b.resolve("coverage.tsv")));
    }
}
