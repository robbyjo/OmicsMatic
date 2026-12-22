/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class PrsComparisonTest {
    @TempDir Path dir;

    private Path test(int expected,String names,String... rows) throws IOException {
        Path input = dir.resolve("input "+UUID.randomUUID()+".tsv");
        if (expected!=3) Files.writeString(input,("panel metric trait model estimate\n"
                +String.join("\n",rows)+"\n").replace(' ','\t'));
        Path out = dir.resolve(UUID.randomUUID().toString());
        var log = new ByteArrayOutputStream();
        String[] args = {"prs-validation","compare","--input",input.toString(),"--models",names,"--out",out.toString()};
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args,stream,stream),log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        for (String f : List.of("ranks","models","pairs"))
            assertEquals(expected==0,Files.exists(out.resolve(f+".tsv")));
        if (expected!=0) assertTrue(log.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        return out;
    }

    private List<String> get(Path out,String file,String column) throws IOException {
        var rows = Files.readAllLines(out.resolve(file+".tsv"));
        int k = Arrays.asList(rows.get(0).split("\t")).indexOf(column);
        assertTrue(k>=0,column);
        return rows.stream().skip(1).map(s -> s.split("\t",-1)[k]).toList();
    }

    private double first(Path out,String key) throws IOException {
        return Double.parseDouble(get(out,"pairs",key).get(0));
    }

    @Test void pairedStatisticsPreserveDirectionAndExactIds() throws Exception {
        var out = test(0,"ref,new","a r2 01 new .5","a r2 1 ref .25","a r2 x ref .25",
                "a r2 01 ref .25","a r2 x new .25","a r2 1 new .75");
        assertEquals(List.of("01","01","1","1","x","x"),get(out,"ranks","trait"));
        assertEquals(2,first(out,"wins"));
        assertEquals(0,first(out,"losses"));
        assertEquals(1,first(out,"ties"));
        assertEquals(.25,first(out,"mean_delta"));
        assertEquals(.25,first(out,"median_delta"));
        assertEquals(.25,first(out,"sd_delta"));
        assertEquals(Math.sqrt(3),first(out,"t"),1e-14);
        assertEquals(1-Math.sqrt(.6),first(out,"p"),1e-13);
        assertEquals(2,first(out,"df"));
        assertEquals(.25-4.30265272975*.25/Math.sqrt(3),first(out,"lower"),1e-9);
        assertEquals(.25+4.30265272975*.25/Math.sqrt(3),first(out,"upper"),1e-9);
    }

    @Test void rankTiesAndAllContrasts() throws Exception {
        var out = test(0,"x,y,z","a auc 1 z .52","a auc 1 x .8","a auc 1 y .8",
                "a auc 2 x .55","a auc 2 z .6","a auc 2 y .51");
        assertEquals(List.of("1.5","1.5","3.0","2.0","3.0","1.0"),get(out,"ranks","rank"));
        assertEquals(List.of("true","true","false","false","false","true"),get(out,"ranks","leader"));
        assertEquals(List.of("0","0","1"),get(out,"models","first"));
        assertEquals(List.of("1","1","0"),get(out,"models","tied_first"));
        assertEquals(List.of("1","1","1"),get(out,"models","auc_gt_055"));
        assertEquals(List.of("x","x","y"),get(out,"pairs","baseline"));
        assertEquals(List.of("y","z","z"),get(out,"pairs","alternative"));
    }

    @Test void consistentDenominatorsAcrossPairs() throws Exception {
        var out = test(0,"x,y,z","a auc 1 x .5","a auc 1 y .6","a auc 1 z NA",
                "a auc 2 x .4","a auc 2 y .5","a auc 3 x .7","a auc 3 y .8","a auc 3 z .9");
        assertEquals(Collections.nCopies(3,"1"),get(out,"pairs","n"));
        assertEquals(Collections.nCopies(3,"2"),get(out,"models","skipped"));
        assertEquals("MISSING_ESTIMATE",get(out,"ranks","reason").get(2));
        assertEquals("MISSING_MODEL",get(out,"ranks","reason").get(5));
        assertEquals("TOO_FEW_TRAITS",get(out,"pairs","reason").get(0));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIPPED 2 incomplete"));
    }

    @Test void ratiosAndZeroDenominators() throws Exception {
        var out = test(0,"x,y","g r2 1 x .125","g r2 1 y .5","g r2 2 x .5","g r2 2 y .5",
                "g r2 3 x 0","g r2 3 y .25");
        assertEquals(3,first(out,"n"));
        assertEquals(2,first(out,"ratio_n"));
        assertEquals(2.5,first(out,"mean_ratio"));
        assertEquals(2,first(out,"ratio_of_means"));
        assertEquals("NA",get(out,"models","auc_gt_055").get(0));
    }

    @Test void constantAndZeroBaseline() throws Exception {
        var out = test(0,"a,b","p auc 1 a 0","p auc 2 a 0","p auc 1 b .25","p auc 2 b .25");
        assertEquals("CONSTANT_DIFFERENCE",get(out,"pairs","reason").get(0));
        for (String k : List.of("t","p","mean_ratio","ratio_of_means","lower","upper"))
            assertEquals("NA",get(out,"pairs",k).get(0));
    }

    @Test void noCompleteTraits() throws Exception {
        var out = test(0,"x,y","a r2 q x .1","a r2 p y .9");
        assertEquals(0,first(out,"n"));
        assertEquals("NA",get(out,"pairs","mean_delta").get(0));
        assertEquals("NA",get(out,"models","mean_rank").get(0));
    }

    @Test void separatePanelsAndMetrics() throws Exception {
        var out = test(0,"a,b","I auc 01 a .5","I auc 01 b .6","I r2 01 a .1","I r2 01 b .1",
                "i r2 01 a .6","i r2 01 b .2","I partial_r2 01 a .8","I partial_r2 01 b .4");
        assertEquals(List.of("1","0","0","0"),get(out,"pairs","wins"));
        assertEquals(List.of("0","0","1","1"),get(out,"pairs","losses"));
        assertEquals(List.of("0","1","0","0"),get(out,"pairs","ties"));
    }

    @Test void rejectDuplicateAndUnexpectedModels() throws Exception {
        test(2,"a,b","g auc x b NA","g auc x b .75");
        test(2,"a,a","g auc x a .5");
        test(2,"a","g auc x a .5");
        test(2,"a,b","g auc x other .51");
        test(2,"a,,b","g auc x b .6");
    }

    @Test void rejectBadValuesAndMetrics() throws Exception {
        for (String x : List.of("-0.1","55","NaN","1e-600","1.1","Infinity","0x1.0p0"))
            test(2,"a,b","g auc x a "+x);
        test(2,"a,b","g accuracy x b .5");
        test(2,"a,b","g auc NA a .2");
        test(2,"a,b");
    }

    @Test void unavailableFile() throws Exception {
        test(3,"a,b");
    }
}
