/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.jlinalg.cli.Macs3HmmratacPeaks.Segment;

/** Expected narrowPeak bytes obtained from MACS3 3.0.3 save_accessible_regions + bedGraphTrackI. */
class Macs3HmmratacPeaksTest {
    @TempDir Path tmp;
    private static List<Segment> triple(String c,int a,int b,int d,int e) {
        return List.of(new Segment(c,a,b,"nuc"),new Segment(c,b,d,"open"),new Segment(c,d,e,"nuc"));
    }
    private static List<Segment> states(int shift) {
        List<Segment> all=new ArrayList<>(triple("chr1",0,10,40,50));
        all.addAll(List.of(new Segment("chr1",50,70,"open"),new Segment("chr1",70,80,"nuc"),
                new Segment("chr1",80,99,"open"),new Segment("chr1",99,110,"nuc")));
        return all.stream().map(s->new Segment(s.chrom(),s.start()+shift,s.end()+shift,s.state())).toList();
    }
    private static final String TIES="0 15 1.2\n15 19 2.56\n19 22 0\n22 28 2.56\n28 32 0\n32 39 2.56\n39 50 0\n50 55 .5\n55 64 3.1\n64 110 0\n";
    private static String chr1(String rows,int shift) {
        StringBuilder text=new StringBuilder();
        for (String row:rows.split("\n")) {
            String[] x=row.split(" ");
            text.append("chr1\t").append(Integer.parseInt(x[0])+shift).append('\t')
                    .append(Integer.parseInt(x[1])+shift).append('\t').append(x[2]).append('\n');
        }
        return text.toString();
    }
    private String result(List<Segment> states,String track,int minLength) throws IOException {
        Path dir=Files.createTempDirectory(tmp,"case");
        Path peak=dir.resolve("out.narrowPeak"), fc=Files.writeString(dir.resolve("fc.bdg"),track);
        int count=Macs3HmmratacPeaks.write(states,fc,minLength,peak);
        String text=Files.readString(peak);
        assertEquals(text.lines().count(),count);
        return text;
    }
    private static String row(String chrom,int start,int end,int name,int score,int offset) {
        return chrom+"\t"+start+"\t"+end+"\tMACS_peak_"+name+"\t"+score+"\t.\t0\t0\t0\t"+offset+"\n";
    }
    @Test void clippedTiedCentersUseLowerMedianAndFloat32PeakScore() throws Exception {
        String second=row("chr1",50,70,2,30,9);
        assertEquals(row("chr1",10,40,1,25,15)+second,result(states(0),chr1(TIES,0),30));
        assertEquals(row("chr1",10,40,1,25,7)+second,result(states(0),chr1(TIES.replace("32 39 2.56","32 39 1.5"),0),30));
    }
    @Test void zeroBaselineAndInternalGapMatchTheOriginalEndIndexedTrack() throws Exception {
        assertEquals(row("chr1",10,40,1,0,20),result(states(0),chr1("20 110 0",0),0));
        assertEquals(row("chr1",10,40,1,30,17)+row("chr1",50,70,2,40,13),
                result(states(0),chr1("0 14 1\n25 45 3\n50 56 2\n63 90 4\n100 110 0",0),0));
    }
    @Test void aConsumedScorePlateauTruncatesTheFollowingCandidateOrFails() throws Exception {
        assertEquals(row("chr1",10,40,1,12,15)+row("chr1",60,70,2,49,5),
                result(states(0),chr1("0 60 1.2\n60 95 4.9\n95 110 0",0),0));
        IOException failure=assertThrows(IOException.class,()->result(states(0),chr1("0 90 1\n90 110 2",0),0));
        assertTrue(failure.getMessage().contains("empty overlap"));
    }
    @Test void strictSpanAndTheFinalOpenOmissionApplyBeforeRefinement() throws Exception {
        assertEquals("",result(states(0),chr1(TIES,0),40));
        List<Segment> three=new ArrayList<>(triple("chr2",0,10,40,50));
        three.addAll(triple("chr1",0,10,20,30)); three.addAll(triple("chr3",0,10,30,40));
        assertEquals(row("chr1",10,20,1,20,5)+row("chr2",10,40,2,10,15),
                result(three,"chr2\t0\t50\t1\nchr1\t0\t50\t2\nchr3\t0\t50\t3\n",0));
    }
    @Test void midpointRetainsObservedSignedCIntegerOverflowOnLongContigs() throws Exception {
        int s=1_500_000_000;
        assertEquals(row("chr1",s+10,s+40,1,25,-2147483633)+row("chr1",s+50,s+70,2,30,-2147483638),
                result(states(s),chr1(TIES,s),0));
    }
    @Test void malformedOverlapsAndNonfiniteScoresFailWithoutPublishingPeaks() {
        assertThrows(IOException.class,()->result(states(0),chr1("0 10 1\n5 50 2",0),0));
        assertThrows(IOException.class,()->result(states(0),chr1("0 50 NaN",0),0));
    }
}
