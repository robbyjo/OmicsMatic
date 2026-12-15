/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GgdistDotsTest {
    @TempDir Path dir;

    @Test void fixedViewportCentersMatchPinnedGgdistAndBeeswarmOnBothSides() {
        // Original ggdist::bin_dots with beeswarm 0.4.0; includes unsorted input and a tie.
        double[] x = {.4,.44,.46,.1,.1,.12,.101,.8};
        double[] top = {.34494,.42967967665739581,.34494,.34494,.51441935331479172,.42967967665739581,.60428686911443985,.34494};
        double[] both = {.3,.38473967665739583,.3,.3,.46947935331479174,.38473967665739583,.21013248420035191,.3};
        for (boolean centered : new boolean[]{false,true}) {
            double[] offsets = GgdistDots.offsets(x,.06,centered);
            double height = .06 * 1.07 * 7 / 5;
            for (int i = 0; i < x.length; i++) {
                double y = .3 + offsets[i] * height + (centered ? 0 : height / 2);
                assertEquals(centered ? both[i] : top[i],y,3e-15);
            }
        }
    }

    @Test void honorsObservationLabelsOpacityAndOrientation() throws Exception {
        Path in = dir.resolve("input.tsv");
        Files.writeString(in,"group\tvalue\tlabel\talpha\tbaseline\nATAC\t1\tA&x\t0.3\t0.25\nATAC\t1\tB\t1\t0.25\n");
        var options = new HashMap<>(Map.of("input",in.toString(),"value","value","group","group","observation","label",
            "alpha","alpha","baseline-column","baseline","bin-width-npc","0.06","axis-min","0","axis-max","2","orientation","vertical"));
        options.put("side","both");
        GgdistDots.run(options,dir,new HashMap<>(),new ArrayList<>());
        var rows = Files.readAllLines(dir.resolve("dots.tsv"));
        assertEquals(3,rows.size());
        assertEquals("A&x",rows.get(1).split("\t")[1]);
        assertEquals(.25,Double.parseDouble(rows.get(1).split("\t")[4]));
        assertEquals(.5,Double.parseDouble(rows.get(1).split("\t")[5]));
        assertEquals(.3,Double.parseDouble(rows.get(1).split("\t")[7]));
        var file = dir.resolve("dots.svg");
        assertEquals(2,DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(file.toFile()).getElementsByTagName("circle").getLength());
        assertTrue(Files.readString(file).contains("A&amp;x"));
    }

    @Test void requiresAnExplicitResolvedDiameterAndConsistentGroupBaseline() throws Exception {
        Path in = dir.resolve("input.tsv");
        Files.writeString(in,"value\tbaseline\n1\t0.25\n1\t0.8\n");
        var o = new HashMap<>(Map.of("input",in.toString(),"baseline-column","baseline"));
        assertThrows(IllegalArgumentException.class,() -> GgdistDots.run(o,dir,new HashMap<>(),new ArrayList<>()));
        o.put("bin-width","1");
        assertThrows(java.io.IOException.class,() -> GgdistDots.run(o,dir,new HashMap<>(),new ArrayList<>()));
    }
}
