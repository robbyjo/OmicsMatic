/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AmpliconClassifierStudyTest {
    @TempDir Path tmp;
    private String file(String name,String text) throws IOException {
        Path p=tmp.resolve(name);Files.writeString(p,text);return p.toString();
    }

    @Test void pooledHumanFigureLeavesAmbiguousCallsInTheAudit() throws Exception {
        String f=file("counts.tsv","class\trepeat_breakpoints\tbreakpoints\nBFB\t23\t5134\nLinear\t56\t18040\n"
                +"Complex-non-cyclic\t84\t28422\necDNA\t134\t28682\nBFB|ecDNA\t3\t15\n");
        var manifest=new HashMap<String,Object>();
        AmpliconClassifierStudy.junctions(Map.of("counts",f),tmp,manifest,new ArrayList<>());
        assertEquals(15L,manifest.get("excluded_breakpoints"));
        try (var t=PhmTables.open(tmp.resolve("comparison.tsv"),"p_value")) {
            assertEquals(.0008924639423919061,Double.parseDouble(t.iterator().next().get("p_value")),1e-14);
        }
    }

    @Test void strictCutoffAndManyToOneRetentionUseDistinctAmplicons() throws Exception {
        String roster=file("r.tsv","amplicon\tpatient\ttimepoint\tclass\nA\tP\tT1\tecDNA\nB\tP\tT1\tecDNA\n"
                +"C\tP\tT2\tecDNA\nD\tP\tT1\tChrAmp\nE\tP\tT2\tChrAmp\n");
        String pairs=file("p.tsv","Amp1\tAmp2\tamplicon_classification_1\tamplicon_classification_2\tSimScorePvalue\n"
                +"A\tC\tecDNA\tecDNA\t0.04\nB\tC\tecDNA\tecDNA\t0.001\nD\tE\tChrAmp\tChrAmp\t0.05\n");
        var manifest=new HashMap<String,Object>();
        AmpliconClassifierStudy.longitudinal(Map.of("input",pairs,"amplicons",roster),tmp,manifest,new ArrayList<>());
        assertEquals(2L,manifest.get("selected_pairs"));
        assertEquals(1L,manifest.get("excluded_by_p"));
        try(var t=PhmTables.open(tmp.resolve("retention.tsv"),"shared")) {
            var rows=t.getRecords();
            assertEquals(List.of("2","0","1","0"),rows.stream().map(r->r.get("shared")).toList());
        }
    }

    @Test void independentFigure3DenominatorsAndInvalidRosterAreExplicit() throws Exception {
        String pairs=file("p.tsv","amplicon_classification_1\tamplicon_classification_2\tcount\n"
                +"Non-ecDNA\tNon-ecDNA\t46\nNon-ecDNA\tecDNA\t4\nNon-ecDNA\tNo amp/Invalid\t1\n");
        String counts=file("r.tsv","timepoint\tclass\tshared\ttotal\nT1\tecDNA\t30\t55\nT2\tecDNA\t30\t61\n"
                +"T1\tChrAmp\t46\t288\nT2\tChrAmp\t46\t197\n");
        AmpliconClassifierStudy.longitudinal(Map.of("input",pairs,"retention",counts),tmp,new HashMap<>(),new ArrayList<>());
        try(var t=PhmTables.open(tmp.resolve("transitions.tsv"),"all_pairs_from_T1_class")) {
            assertTrue(t.getRecords().stream().allMatch(r->r.get("all_pairs_from_T1_class").equals("51")));
        }
        try(var t=PhmTables.open(tmp.resolve("T1/comparison.tsv"),"p_value")) {
            assertEquals(8.539228e-10,Double.parseDouble(t.iterator().next().get("p_value")),1e-15);
        }
        String roster=file("bad.tsv","amplicon\tpatient\ttimepoint\tclass\nA\tP\tT1\tecDNA\n");
        assertThrows(IOException.class,()->AmpliconClassifierStudy.longitudinal(Map.of("input",pairs,"amplicons",roster),
                tmp,new HashMap<>(),new ArrayList<>()));
    }
}
