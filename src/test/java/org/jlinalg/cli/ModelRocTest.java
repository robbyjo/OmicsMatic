/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ModelRocTest {
    @TempDir Path tmp;
    private static final String HEAD = "id\toutcome\tx\ty\n";
    private static final String DATA = HEAD+"a\t0\t-0.0\t1\nb\t1\t0.0\t2\nc\t1\t2\t3\nd\t0\t1\t2\n";
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> metadata = new LinkedHashMap<>();

    private Path check(String text,String scores,String direction) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"roc");
        Path file = dir.resolve("observations.tsv");
        Files.writeString(file,text);
        warnings.clear();
        metadata.clear();
        ModelRoc.run(file,dir,Map.of("scores",scores,"direction",direction),metadata,warnings);
        return dir;
    }

    private static List<String[]> data(Path dir,String name) throws Exception {
        return Files.readAllLines(dir.resolve(name+".tsv")).stream().skip(1).map(s -> s.split("\t",-1)).toList();
    }

    @Test void signedZeroHasOnlyOneThresholdAndHalfCredit() throws Exception {
        Path d = check(DATA,"x","higher");
        var curve = data(d,"curve");
        assertEquals(4,curve.size());
        assertEquals(Double.NEGATIVE_INFINITY,Double.parseDouble(curve.get(0)[1]));
        assertEquals(Double.POSITIVE_INFINITY,Double.parseDouble(curve.get(3)[1]));
        assertEquals(0.5,Double.parseDouble(curve.get(1)[1]));
        assertEquals(0.5,Double.parseDouble(curve.get(1)[2]));
        assertEquals(0.5,Double.parseDouble(curve.get(1)[3]));
        assertEquals(0.625,Double.parseDouble(data(d,"auc").get(0)[4]));
        assertTrue(data(d,"paired").isEmpty());
    }

    @Test void adjacentScoresUseTheIncludedBoundaryInEitherDirection() throws Exception {
        double x=1, y=Math.nextUp(x);
        String text = HEAD+"a\t0\t"+x+"\t0\nb\t1\t"+y+"\t0\n";
        for (var mode : List.of("higher","lower")) {
            var curve=data(check(text,"x",mode),"curve");
            boolean high=mode.equals("higher");
            assertEquals(3,curve.size());
            assertEquals(high ? y : x,Double.parseDouble(curve.get(1)[1]));
            assertEquals(high ? 1 : 0,Double.parseDouble(curve.get(1)[2]));
            assertEquals(high ? 1 : 0,Double.parseDouble(curve.get(1)[3]));
        }
    }

    @Test void extremeFiniteScoresKeepFiniteMidpoints() throws Exception {
        String text=HEAD+"a\t0\t1e308\t-1e308\nb\t1\t1.6e308\t1e308\n";
        var curve=data(check(text,"x,y","higher"),"curve");
        assertEquals(1.3,Double.parseDouble(curve.get(1)[1])/1e308,1e-14);
        assertEquals(0.0,Double.parseDouble(curve.get(4)[1]));
    }

    @Test void autoUsesMediansRatherThanMeansAndWarnsAboutOppositeDirections() throws Exception {
        String text=HEAD+"a\t0\t11\t2\nb\t0\t12\t2\nc\t0\t-1000\t2\n"
                +"d\t1\t3\t5\ne\t1\t3\t6\nf\t1\t4\t7\n";
        var auc=data(check(text,"x,y","auto"),"auc");
        assertEquals("lower",auc.get(0)[1]);
        assertEquals("higher",auc.get(1)[1]);
        assertEquals(2.0/3,Double.parseDouble(auc.get(0)[4]),1e-14);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Opposite")));
    }

    @Test void equalMediansResolveToHigher() throws Exception {
        String text=HEAD+"a\t0\t1\t2\nb\t0\t3\t2\nc\t1\t0\t2\nd\t1\t4\t2\n";
        assertEquals("higher",data(check(text,"x","auto"),"auc").get(0)[1]);
        assertFalse(warnings.isEmpty());
    }

    @Test void zeroVarianceNonzeroDifferenceHasSignedInfiniteZ() throws Exception {
        String text=HEAD+"a\t0\t1\t3\nb\t0\t1\t4\nc\t1\t2\t1\nd\t1\t3\t1\n";
        String[] row=data(check(text,"x,y","higher"),"paired").get(0);
        assertEquals(-1,Double.parseDouble(row[2]));
        assertEquals(0,Double.parseDouble(row[3]));
        assertEquals(Double.NEGATIVE_INFINITY,Double.parseDouble(row[6]));
        assertEquals(0,Double.parseDouble(row[7]));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("paired variance")));
    }

    @Test void compareWithAllCaseControlPairsAndEvaluateEveryThreshold() throws Exception {
        var rng=new Random(42);
        for (int n : List.of(7,43,108)) {
            int m=n/3;
            int[] values=new int[n];
            var table=new StringBuilder(HEAD);
            for (int i=0;i<n;i++) {
                values[i]=rng.nextInt(8)-4;
                table.append(i).append('\t').append(i<m?1:0).append('\t').append(values[i]).append("\t0\n");
            }
            for (String mode : List.of("higher","lower")) {
                boolean high=mode.equals("higher");
                Path out=check(table.toString(),"x",mode);
                double credit=0;
                for (int i=0;i<m;i++) {
                    for (int j=m;j<n;j++) {
                        if (values[i]==values[j]) credit+=0.5;
                        else if ((values[i]>values[j])==high) credit++;
                    }
                }
                assertEquals(credit/m/(n-m),Double.parseDouble(data(out,"auc").get(0)[4]),1e-14);
                var curve=data(out,"curve");
                assertEquals(Arrays.stream(values).distinct().count()+1,curve.size());
                for (String[] row : curve) {
                    double t=Double.parseDouble(row[1]);
                    int tp=0,tn=0;
                    for (int i=0;i<n;i++) {
                        boolean called=high ? values[i]>=t : values[i]<=t;
                        if (i<m && called) tp++;
                        if (i>=m && !called) tn++;
                    }
                    assertEquals((double)tp/m,Double.parseDouble(row[2]),1e-14);
                    assertEquals((double)tn/(n-m),Double.parseDouble(row[3]),1e-14);
                }
            }
        }
    }

    @Test void detectsDuplicateReservedOrBlankScoreNames() {
        for (String option : List.of("x,x","id,x","outcome","x,","x,,y"))
            assertThrows(Exception.class,()->check(DATA,option,"higher"));
    }

    @Test void rejectsUnusableSubsetIndicators() throws Exception {
        Path file=tmp.resolve("flags.tsv");
        Files.writeString(file,"id\toutcome\tsplit\tunrelated\tx\na\t1\tevaluation\t1\t4\n"
                +"b\t0\tevaluation\t1\t2\nc\t0\tother\t2\t3\n");
        for (String subset : List.of("evaluation","unrelated"))
            assertThrows(java.io.IOException.class,()->ModelRoc.run(file,Files.createTempDirectory(tmp,"out"),
                    Map.of("scores","x","subset",subset),metadata,warnings));
    }
}
