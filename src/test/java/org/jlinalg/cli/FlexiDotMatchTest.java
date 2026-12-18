/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.jlinalg.cli.FlexiDotMatch.Segment;
import static org.junit.jupiter.api.Assertions.*;

class FlexiDotMatchTest {
    private static FlexiDotMatch.Result run(String x,String y) { return FlexiDotMatch.compare(x,y,50); }

    @Test void lastWordAndReverseCoordinates() {
        String x = "C".repeat(11)+"A".repeat(50), y = "G".repeat(7)+"T".repeat(50)+"C".repeat(12);
        assertEquals(List.of(new Segment(12,57,61,8,true)),run(x,y).segments());
    }
    @Test void coincidentPalindromicWordsStaySeparate() {
        String a = "A".repeat(25)+"T".repeat(25);
        assertEquals(List.of(new Segment(1,1,50,50,false),new Segment(1,50,50,1,true)),run(a,a).segments());
    }
    @Test void allRepeatedHits() {
        var r = run("A".repeat(52),"A".repeat(51));
        assertEquals(51,r.forward());
        assertEquals(0,r.reverse());
        assertEquals(List.of(new Segment(1,1,51,51,false),new Segment(1,2,50,51,false),
                new Segment(2,1,52,51,false),new Segment(3,1,52,50,false)),r.segments());
    }
    @Test void eligibleTouchingIntervals() {
        String a = "A".repeat(26)+"N".repeat(48)+"C".repeat(26);
        assertEquals(List.of(new Segment(1,1,100,100,false)),run(a,a).segments());
    }
    @Test void oneBaseBetweenIntervals() {
        String a = "A".repeat(26)+"N".repeat(49)+"C".repeat(26);
        assertEquals(List.of(new Segment(1,1,50,50,false),new Segment(52,52,101,101,false)),run(a,a).segments());
    }
    @Test void thresholdAndLiteralAmbiguities() {
        for (int n = 0; n <= 50; n++) {
            String a = "N".repeat(n)+"R".repeat(50-n);
            assertEquals(n <= 24 ? 50 : 0,run(a,a).forward());
            assertEquals(0,run("A".repeat(50),a).forward());
        }
        assertEquals("NBDHVKMWSRYACGT",FlexiDotMatch.reverseComplement("ACGTRYSWKMBDHVN"));
    }
    @Test void invalidOrImpossible() {
        assertTrue(run("A".repeat(49),"A".repeat(50)).segments().isEmpty());
        assertThrows(IllegalArgumentException.class,()->FlexiDotMatch.compare("A","A",0));
        assertThrows(IllegalArgumentException.class,()->FlexiDotMatch.reverseComplement("U"));
    }

    // Independent point-by-point oracle. It has no rolling hashes or interval union state.
    @ParameterizedTest @ValueSource(ints={1,2,3,4,5,7,9,12,16,24,25,49,50,51,60,90})
    void matchesExhaustivePointCoverage(int word) {
        Random rng = new Random(9623L+word);
        for (int trial = 0; trial < 14; ++trial) {
            String alphabet = switch (trial % 4) { case 0 -> "A"; case 1 -> "AT"; case 2 -> "ACNN"; default -> "ACGTRYSWKMBDHVN"; };
            String x = random(rng,alphabet,60+rng.nextInt(20));
            String y = trial%2 == 0 ? random(rng,alphabet,55+rng.nextInt(13)) : x.substring(3)+"CCC";
            if (trial % 3 == 1) y = FlexiDotMatch.reverseComplement(y);
            Set<Segment> expect = new HashSet<>();
            int[] longest = new int[2];
            for (int strand = 0; strand < 2; strand++) {
                String b = strand == 0 ? y : FlexiDotMatch.reverseComplement(y);
                for (int d = 1-b.length();d < x.length();d++) {
                    BitSet points = new BitSet();
                    for (int i = Math.max(0,d); i + word <= Math.min(x.length(),b.length()+d);i++) {
                        String s = x.substring(i,i+word);
                        if (s.equals(b.substring(i-d,i-d+word)) &&
                                s.chars().filter(c->c=='N').count()*100 <= 49*word) points.set(i,i+word);
                    }
                    for (int lo = points.nextSetBit(0); lo >= 0;) {
                        int hi = points.nextClearBit(lo);
                        longest[strand] = Math.max(longest[strand],hi-lo);
                        expect.add(new Segment(lo+1,strand==0 ? lo-d+1 : b.length()-lo+d,
                                hi,strand==0 ? hi-d : b.length()-hi+d+1,strand==1));
                        lo = points.nextSetBit(hi);
                    }
                }
            }
            var actual = FlexiDotMatch.compare(x,y,word);
            assertEquals(expect.size(),actual.segments().size());
            assertEquals(expect,new HashSet<>(actual.segments()));
            assertEquals(longest[0],actual.forward());
            assertEquals(longest[1],actual.reverse());
        }
    }
    private static String random(Random rng,String alphabet,int n) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < n; i++) s.append(alphabet.charAt(rng.nextInt(alphabet.length())));
        return s.toString();
    }
}
