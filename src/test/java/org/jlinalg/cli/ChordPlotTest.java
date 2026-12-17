/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ChordPlotTest {
    @TempDir Path tmp;

    private Path diagram(String body,String sort) throws Exception {
        Files.writeString(tmp.resolve("t"),"id\tsource\ttarget\tweight\n"+body);
        Path out=Files.createTempDirectory(tmp,"out");
        ChordPlot.run("chord",tmp.resolve("t"),out,Map.of("sort",sort),new HashMap<>(),new ArrayList<>());
        return out;
    }

    @Test void repeatedEdgesAndSelfLinksMatchCirclize() throws Exception {
        String body="r1\tA\tC\t1\nr2\tB\tA\t2\nr3\tB\tB\t4\nr4\tC\tB\t8\nr5\tA\tC\t16\nr6\tB\tC\t32\nr7\tB\tA\t64\n";
        var dir=diagram(body,"default");
        var rows=Files.readAllLines(dir.resolve("links.tsv"));
        // circlize 0.4.18 chordDiagramFromDataFrame with self.link=2
        int[][] expected={{1,4,1,57},{1,4,2,83},{4,6,102,114},{1,5,8,110},{2,3,17,56},{3,2,98,40},{2,3,66,81}};
        for (int i=0;i<expected.length;i++) {
            String[] f=rows.get(i+1).split("\t");
            int[] idx={4,5,7,9};
            for (int j=0;j<4;j++) assertEquals(expected[i][j],Double.parseDouble(f[idx[j]]));
        }
        var sectors=Files.readAllLines(dir.resolve("sectors.tsv"));
        assertEquals(243.342519685039,Double.parseDouble(sectors.get(1).split("\t")[4]),1e-10);
        assertEquals("6.0",Files.readAllLines(diagram(body,"asis").resolve("links.tsv")).get(3).split("\t")[7]);
    }

    @Test void weightSortAndDisjointGaps() throws Exception {
        var p=diagram("a\tA\tB\t1\nb\tA\tB\t3\nc\tA\tB\t3\n","weight");
        assertEquals("6.0",Files.readAllLines(p.resolve("links.tsv")).get(1).split("\t")[6]);
        var s=Files.readAllLines(p.resolve("sectors.tsv"));
        assertEquals("355.0",s.get(1).split("\t")[3]);
        assertEquals("175.0",s.get(2).split("\t")[3]);
    }

    @Test void trackScaleIsIndependentAndZeroIsAllowed() throws Exception {
        var links=Files.writeString(tmp.resolve("l"),"id\tsource\tstart1\tend1\ttarget\tstart2\tend2\nq\tA\t2\t2\tB\t2\t3\n");
        var s=Files.writeString(tmp.resolve("s"),"sector\tstart\tend\nA\t1\t5\nB\t2\t6\n");
        var t=Files.writeString(tmp.resolve("t"),"track\tsector\tstart\tend\tvalue\nW\tA\t1\t2\t0\nY\tB\t3\t6\t6\n");
        var opts=Map.of("tracks",t.toString(),"sectors",s.toString());
        var w=new ArrayList<String>();
        ChordPlot.run("links",links,tmp,opts,new HashMap<>(),w);
        assertEquals(2,w.size());
        assertEquals("6.0",Files.readAllLines(tmp.resolve("tracks.tsv")).get(2).split("\t")[5]);
        Files.writeString(t,"W\tA\t2\t4\t-3\n",StandardOpenOption.APPEND);
        assertThrows(IOException.class,()->ChordPlot.run("links",links,tmp,opts,new HashMap<>(),w));
    }
}
