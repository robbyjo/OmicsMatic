/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GastonNativeTest {
    @TempDir Path temp;
    final ByteArrayOutputStream errors = new ByteArrayOutputStream();

    private int invoke(String data, String output, String... extra) throws Exception {
        Path input = Files.writeString(temp.resolve("input.tsv"), data);
        var args = new java.util.ArrayList<>(List.of("qq","--input",input.toString(),"--out",temp.resolve(output).toString()));
        args.addAll(Arrays.asList(extra));
        errors.reset();
        return GastonNative.run(args.toArray(String[]::new), System.out, new PrintStream(errors));
    }

    @Test void missingAndZeroExcludedFromDenominatorAndTiesKept() throws Exception {
        String rows = "name\tP\tother\ns0\t0\tx\ns1\tNA\tx\ns2\tNaN\tx\ns3\t\tx\ns4\t1\tx\ns5\t.1\tx\ns6\t.1\tx\n";
        assertEquals(0,invoke(rows,"fit","--p-column","P","--thinning","false"));
        var points = Files.readAllLines(temp.resolve("fit/points.tsv"));
        assertEquals(4,points.size());
        for (int i=1;i<=3;i++) {
            var pair=points.get(i).split("\t");
            assertEquals(-Math.log10((4-i)/4.),Double.parseDouble(pair[0]),1e-15);
            assertEquals(i==1 ? 0 : 1,Double.parseDouble(pair[1]),1e-15);
        }
        assertTrue(errors.toString().contains("1 zero"));
        assertTrue(Files.readString(temp.resolve("fit/WARNINGS.md")).contains("3 missing"));
        var svg=javax.xml.parsers.DocumentBuilderFactory.newInstance().newDocumentBuilder()
                .parse(temp.resolve("fit/qq.svg").toFile());
        assertEquals(3,svg.getElementsByTagName("circle").getLength());
        assertEquals(1,svg.getElementsByTagName("polygon").getLength());
    }

    @Test void betaBandUsesTwoHundredFractionalRanksAndPointwiseTails() {
        var band=GastonNative.band(9,.8);
        assertEquals(200,band.length);
        assertEquals(1,band[0][0],1e-13);
        assertEquals(-Math.log10(1-Math.pow(.1,1./9)),band[0][1],1e-12);
        assertEquals(-Math.log10(1-Math.pow(.9,1./9)),band[0][2],1e-12);
        assertEquals(-Math.log10(Math.pow(.9,1./9)),band[199][1],1e-12);
        assertTrue(band[65][0]>band[66][0]);
        assertTrue(band[65][1]<band[65][2]);
    }

    @Test void defaultCullsNearPointsButLeavesTheExtremeRanks() throws Exception {
        StringBuilder data=new StringBuilder("p\n");
        for(int i=1;i<=20000;i++) data.append(i/20001.).append('\n');
        assertEquals(0,invoke(data.toString(),"thin"));
        var p=Files.readAllLines(temp.resolve("thin/points.tsv"));
        assertTrue(p.size()>2 && p.size()<20001);
        assertEquals(-Math.log10(20000/20001.),Double.parseDouble(p.get(1).split("\t")[0]),1e-14);
        assertEquals(Math.log10(20001.),Double.parseDouble(p.get(p.size()-1).split("\t")[0]),1e-14);
    }

    @Test void emptyAndConstantHaveActionableStatusesAndSingletonCanBePlotted() throws Exception {
        assertEquals(3,invoke("p\nNA\n0\n","none"));
        assertFalse(Files.exists(temp.resolve("none")));
        assertEquals(3,invoke("p\n.2\n.2\n","constant"));
        assertTrue(errors.toString().contains("--thinning false"));
        assertEquals(0,invoke("p\n1\n","one"));
        assertEquals(201,Files.readAllLines(temp.resolve("one/band.tsv")).size());
    }

    @Test void rejectsMalformedOrAmbiguousValuesWithoutPublishing() throws Exception {
        assertEquals(2,invoke("p\tp\n.2\t.1\n","duplicate"));
        assertEquals(2,invoke("p\n1.01\n","outside"));
        assertEquals(2,invoke("p\tid\n.2\n","width"));
        assertEquals(2,invoke("p\nabc\n","text"));
        assertEquals(2,invoke("p\n.2\n","cb","--confidence-level","1"));
        assertFalse(Files.exists(temp.resolve("outside")));
    }
}
