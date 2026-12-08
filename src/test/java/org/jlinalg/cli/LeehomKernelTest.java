/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Map;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class LeehomKernelTest {
    @Test void historicalGnuRandValues() {
        var rng=new LeehomRandom(1);
        assertArrayEquals(new int[]{1804289383,846930886,1681692777,1714636915,1957747793},
                new int[]{rng.nextInt(),rng.nextInt(),rng.nextInt(),rng.nextInt(),rng.nextInt()});
    }
    @Test void trimsAnAdapterAndReportsAChimeraOrMissingKeySeparately() {
        String fragment="CAGCGTACCAAGTTCCGA";
        String forward="AGATCGGAAGAGCACACGTCTGAACTCCAG";
        var k=LeehomKernel.fromOptions(Map.of("seed","765432","adapter-forward",forward,"key1","CA"));
        var r=k.single("CA"+fragment+forward,"I".repeat(2+fragment.length()+forward.length()));
        assertEquals(' ',r.code()); assertEquals(fragment,r.sequence()); assertEquals("I".repeat(fragment.length()),r.quality());
        assertEquals('K',k.single("GG"+fragment,"I".repeat(fragment.length()+2)).code());
        assertEquals('D',k.single("CA"+forward,"I".repeat(forward.length()+2)).code());
    }
    @Test void bothHistoricalRevisionsMergeAMeasuredOverlapGeometry() {
        String fragment="AGCCATGTCGGATTACAGTACGATTCGTAC";
        String reverse=new StringBuilder(fragment).reverse().toString().chars()
                .mapToObj(c->Character.toString(LeehomScores.complement((char)c))).reduce("",String::concat);
        String r1=fragment+"AGATCGGAAGAGCACACGTC", r2=reverse+"AGATCGGAAGAGCGTCGTGT";
        for (String revision:new String[]{"1.1.5","fa36f20"}) {
            var k=LeehomKernel.fromOptions(Map.of("seed","17","revision",revision));
            var r=k.pair(r1,"I".repeat(r1.length()),r2,"I".repeat(r2.length()));
            assertEquals(fragment,r.sequence());assertEquals(fragment.length(),r.overlap());
            assertEquals("]".repeat(fragment.length()),r.quality());
        }
    }
    @Test void invalidPriorAndOutOfRangeQualityFailExplicitly() {
        assertThrows(IllegalArgumentException.class,()->LeehomKernel.fromOptions(Map.of("location","4")));
        var k=LeehomKernel.fromOptions(Map.of("seed","1"));
        assertThrows(IllegalArgumentException.class,()->k.single("ACGT","~~~~"));
    }
}
