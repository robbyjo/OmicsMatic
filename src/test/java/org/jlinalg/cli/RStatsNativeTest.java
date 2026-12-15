/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RStatsNativeTest {
    @TempDir Path tmp;
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> manifest = new LinkedHashMap<>();
    private List<String[]> run(String rows) throws IOException {
        Path file = tmp.resolve("folds.tsv");
        Files.writeString(file, "region\tgene\tfold\tsnp\tbeta\tst_err\tp_value\n" + rows);
        RStatsNative.run(Map.of("input", file.toString()), tmp, manifest, warnings);
        return Files.readAllLines(tmp.resolve("pooled.tsv")).stream().skip(1).map(s -> s.split("\t",-1)).toList();
    }
    private static String row(int fold,String id,String b,String se,String p) {
        return "brain\tgene1\t" + fold + "\t" + id + "\t" + b + "\t" + se + "\t" + p + "\n";
    }

    @Test void ranksAllFoldSnpsBeforeIntersectionAndMatchesByName() throws Exception {
        StringBuilder input = new StringBuilder(row(1,"onlyOne","3","1","0.001"));
        for (int f=1; f<=4; f++) {
            String x=row(f,"commonA",Integer.toString(f),"1",f==1 ? ".02" : ".2");
            String y=row(f,"commonB","0","2",f==1 ? ".02" : ".1");
            input.append(f%2==0 ? y+x : x+y);
        }
        var out=run(input.toString());
        assertEquals(2,out.size());
        var a=out.get(0);
        assertEquals("commonA",a[2]);
        assertEquals(2.5,Double.parseDouble(a[3]),1e-14);
        assertEquals(.5,Double.parseDouble(a[4]),1e-14);
        assertEquals(5.73303143758388e-7,Double.parseDouble(a[5]),1e-18);
        assertEquals(2,Double.parseDouble(a[6]));
        assertEquals(.00016,Double.parseDouble(a[7]),1e-18);
        assertArrayEquals(new String[]{"2.5","2.0","2.0","2.0"},Arrays.copyOfRange(a,8,12));
        assertEquals("brain\tgene1\tonlyOne\t2,3,4",Files.readAllLines(tmp.resolve("excluded.tsv")).get(1));
    }

    @Test void missingStatisticsRetainTheirIndependentSummariesAndRNaRanks() throws Exception {
        StringBuilder input = new StringBuilder();
        for (int f=1; f<=4; f++) {
            input.append(row(f,"a",f==1 ? "NA":"1","2","NA"));
            input.append(row(f,"b","1",f==1 ? "NA":"2","NA"));
        }
        var result=run(input.toString());
        assertArrayEquals(new String[]{"NA","1.0","NA","1.0","NA"},Arrays.copyOfRange(result.get(0),3,8));
        assertArrayEquals(new String[]{"NA","NA","NA","2.0","NA"},Arrays.copyOfRange(result.get(1),3,8));
        assertTrue(warnings.stream().anyMatch(s->s.contains("missing statistics")));
    }

    @Test void preservesRegionAndEmptyIntersections() throws Exception {
        var input=new StringBuilder(row(1,"partial","1","1",".2"));
        for (int f=1;f<=4;f++) input.append(row(f,"partial","0","1","0").replace("brain","blood"));
        var result=run(input.toString());
        assertEquals(1,result.size());
        assertEquals("blood",result.get(0)[0]);
        assertEquals(1,Double.parseDouble(result.get(0)[5]));
        assertEquals(0,Double.parseDouble(result.get(0)[7]));
        assertEquals(2,manifest.get("region_gene_groups"));
    }

    @Test void rejectsAmbiguousRowsAndInvalidStatistics() {
        String valid=row(1,"x","1","1",".5");
        assertTrue(assertThrows(IOException.class,()->run(valid+valid)).getMessage().contains("Duplicate"));
        assertThrows(IOException.class,()->run(row(5,"x","1","1",".5")));
        assertThrows(IOException.class,()->run(row(1,"x","1","0",".5")));
        assertThrows(IOException.class,()->run(row(1,"x","1","1","1.1")));
    }
}
