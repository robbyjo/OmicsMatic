/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AmpliconComplexityTest {
    @TempDir Path tmp;
    private static final String SEGMENTS="Segment\t1\t1\t0\t1000\nSegment\t2\t1\t2000\t3000\n";
    private static final String GRAPH="sequence 1:0- 1:1000+ 4 0 1000 10\nsequence 1:2000- 1:3000+ 6 0 1000 10\n"
            +"BreakpointEdge: source\nsequence 1:0- 1:3000+ 990 0 3000 10\n";
    private Map<String,String> prepare(String cycles) throws Exception {
        Files.writeString(tmp.resolve("graph"),GRAPH);
        Files.writeString(tmp.resolve("cycles"),SEGMENTS+cycles);
        return new HashMap<>(Map.of("graph",tmp.resolve("graph").toString(),"cycles",tmp.resolve("cycles").toString()));
    }
    private Map<String,String[]> scores(Map<String,String> options) throws Exception {
        Path result=Files.createTempDirectory(tmp,"out");
        AmpliconComplexity.run(options,result,new HashMap<>(),new ArrayList<>());
        var rows=new LinkedHashMap<String,String[]>();
        var lines=Files.readAllLines(result.resolve("complexity.tsv"));
        for (String s:lines.subList(1,lines.size())) {
            String[] row=s.split("\t"); rows.put(row[0],row);
        }
        return rows;
    }
    @Test void sourceThresholdOmitsFinalEntropyTermAndRetainsRepeatedSegments() throws Exception {
        var options=prepare("Cycle=9;Copy_count=2;CycleClass=Rearranged;Segments=1+,1-\n"
                +"Cycle=5;Copy_count=4;CycleClass=Linear;Segments=0+,2+,0-\n"
                +"Cycle=3;Copy_count=2;CycleClass=Linear;Segments=2-\n");
        Path features=tmp.resolve("features");
        Files.writeString(features,"feature\tcycle\trole\nselected\t9\tinclude\nselected\t5\tinclude\nselected\t9\texclude\n");
        options.put("features",features.toString());
        var r=scores(options);double expected=-.4*Math.log(.4)-.2*Math.log(.2);
        assertEquals(expected,Double.parseDouble(r.get("whole_amplicon")[2]),1e-14);
        assertEquals(expected+Math.log(2),Double.parseDouble(r.get("whole_amplicon")[1]),1e-14);
        assertEquals(-.6*Math.log(.6),Double.parseDouble(r.get("selected")[2]),1e-14);
    }
    @Test void correctedVersionIncludesTheFinalCoveredPath() throws Exception {
        var options=prepare("Cycle=1;Copy_count=2;CycleClass=Linear;Segments=1+\n");
        options.put("entropy-version","0.4.13");
        var result=scores(options);
        assertEquals(Math.log(2),Double.parseDouble(result.get("whole_amplicon")[2]),1e-14);
        options.put("entropy-version","0.4.11");
        assertEquals(Math.log(2)/2,Double.parseDouble(scores(options).get("whole_amplicon")[2]),1e-14);
        options.put("entropy-version","0.4.12");
        assertThrows(java.io.IOException.class,()->scores(options));
    }
    @Test void rawFilteringIsExplicitAndDuplicatePathUsesSourceTextKey() throws Exception {
        var o=prepare("Cycle=1;Copy_count=2;Segments=1+\nCycle=2;Copy_count=2;Segments=1+\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->scores(o));
        o.put("no-lc-filter","true");var r=scores(o);
        assertEquals(-.5*Math.log(.5),Double.parseDouble(r.get("whole_amplicon")[2]),1e-14);
    }
    @Test void longMaskedRegionDropsInternalCycleAndZeroWeightEmitsWarning() throws Exception {
        var o=prepare("Cycle=1;Copy_count=2;Segments=1+\n");Path bed=tmp.resolve("mask");
        Files.writeString(bed,"1\t0\t7501\n");o.put("low-complexity",bed.toString());
        var warnings=new ArrayList<String>();var manifest=new HashMap<String,Object>();
        AmpliconComplexity.run(o,tmp,manifest,warnings);assertEquals(1,manifest.get("masked_cycles"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("Nonpositive total graph weight")));
    }
}
