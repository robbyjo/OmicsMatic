/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MapsPeaksTest {
    @TempDir Path temp;
    private static final String FIT="bin1_mid bin2_mid count dist expected2 ratio2 p_val_reg2 fdr chr\n";
    private Path write(String name,String data) throws IOException {return Files.writeString(temp.resolve(name),data);}
    private Map<String,String> fits(String and,String xor) throws IOException {
        write("and.txt",FIT+and);write("xor.txt",FIT+xor);
        return Map.of("fits",write("fits.tsv","chromosome\tset\tpath\nchr1\tXOR\txor.txt\nchr1\tAND\tand.txt\n").toString(),"bin-size","10000");
    }
    @Test void filtersFitsThenGroupsBothAnchorClassesAndKeepsTiedSummits() throws Exception {
        var options=fits("0 10000 100000 12 9 6 2 0 0.0001 chr1\n"
                +"1 40000 130000 14 9 5 2.8 0.0002 0.0003 chr1\n"
                +"2 200000 400000 15 20 4 3.75 0.00002 0.00009 chr1\n"
                +"3 80000 300000 16 22 4 4 0.00001 0.0001 chr1\n"
                +"4 20000 40000 9 2 1 9 0.001 0.009 chr1\n",
                "0 25000 115000 20 9 5 4 0.0002 0.0001 chr1\n"
                +"1 400000 600000 22 20 10 2.2 0.0003 0.01 chr1\n"
                +"2 2000 18000 15 1.6 12 1.25 0.0003 0.009 chr1\n");
        assertEquals(2,MapsPeaks.inputs(Path.of(options.get("fits"))).size());
        assertEquals(Map.of("fitted_rows",8L,"peaks",5,"clusters",1,"singletons",2L,"bedpe_rows",4L),MapsPeaks.write(options,temp));
        List<String> out=Files.readAllLines(temp.resolve("sig3Dinteractions.bedpe"));
        assertEquals(5,out.size());
        assertEquals("chr1_01",out.get(1).split("\t")[9]);
        String[] leads=out.get(2).split("\t"), bridge=out.get(4).split("\t");
        assertEquals("10000",leads[1]); assertEquals("20000",leads[2]);
        assertEquals("BroadPeak",leads[11]);assertEquals("3",leads[10]);
        assertEquals("1",leads[13]);assertEquals("1",bridge[13]);assertEquals("0",out.get(3).split("\t")[13]);
        List<String> peaks=Files.readAllLines(temp.resolve("peaks.tsv"));
        assertEquals("1.0E-5",peaks.get(3).split("\t")[6]); // The chromosome minimum includes a singleton removed only later by formatting.
        assertEquals("3",peaks.get(5).split("\t")[9]); // bridge lies within the inclusive 15-kb neighborhood of both endpoints.
        String[] sums=Files.readAllLines(temp.resolve("summary.tsv")).get(1).split("\t");
        assertEquals(2./3,Double.parseDouble(sums[2]));assertEquals("4",sums[3]);assertEquals("1",sums[9]);assertEquals("5",sums[15]);
    }

    @Test void formattingUsesGlobalSingletonIndexAndStrictCutoff() throws Exception {
        String header="chr bin1_mid bin2_mid count expected2 fdr lab ClusterSize ClusterType NegLog10P\n";
        Path p=write("authored.peaks",header+"chr2 1 4 20 1 0.0001 chr2_0 1 Singleton 1\n"
                +"chr1 1 4 20 1 0.000099 chr1_0 1 Singleton 1\n"
                +"chr2 1 4 20 1 0.00001 chr2_0 1 Singleton 1\n"
                +"chr1 100 204 13 3 0.000099 chr1_1 2 SharpPeak 5\n"
                +"chr1 103 209 14 4 0.000099 chr1_1 2 SharpPeak 5\n");
        assertEquals(4L,MapsPeaks.format(Map.of("peaks",p.toString(),"bin-size","5"),temp).get("bedpe_rows"));
        var lines=Files.readAllLines(temp.resolve("sig3Dinteractions.bedpe"));
        assertEquals("chr1_01",lines.get(1).split("\t")[9]);assertEquals("chr2_02",lines.get(2).split("\t")[9]);
        assertEquals("1",lines.get(3).split("\t")[13]);assertEquals("1",lines.get(4).split("\t")[13]);
    }

    @Test void originalEmptyAndSingletonOnlyCallsAreVisible() throws Exception {
        var options=fits("0 20000 80000 10 6 5 2 0.001 0.00001 chr1\n","");
        var result=MapsPeaks.write(options,temp);
        assertEquals(0,result.get("peaks"));
        assertTrue(result.get("warnings").toString().contains("zero bin pairs"));
        assertFalse(Files.exists(temp.resolve("sig3Dinteractions.bedpe")));
        write("and.txt",FIT+"0 20000 80000 12 6 5 2.4 0.001 0.00001 chr1\n");
        assertTrue(assertThrows(IOException.class,()->MapsPeaks.write(options,temp)).getMessage().contains("singletons"));
        assertFalse(Files.exists(temp.resolve("peaks.tsv")));
    }
}
