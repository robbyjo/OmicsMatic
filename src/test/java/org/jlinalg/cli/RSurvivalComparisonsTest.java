/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RSurvivalComparisonsTest {
    @TempDir Path tmp;

    private Map<String,String> inputs(boolean signedTime) throws IOException {
        String[] times={"-1","0","0","1","1","3","5","7","9","11","NA","12"};
        int[] events={0,1,1,1,0,1,0,1,0,1,1,0};
        String[] markers={"0","2","2","4","5","1","3","6","7","9","8","NA"};
        StringBuilder data=new StringBuilder("t\te\tx\tgrp\n");
        for(int i=0;i<times.length;i++) {
            String time=times[i];
            if(!signedTime && !time.equals("NA")) time=Integer.toString(Integer.parseInt(time)+1);
            data.append(time).append('\t').append(events[i]).append('\t').append(markers[i])
                    .append('\t').append("ABC".charAt(i%3)).append('\n');
        }
        Path input=tmp.resolve("patients.tsv");
        Files.writeString(input,data);
        return new HashMap<>(Map.of("input",input.toString(),"time","t","event","e"));
    }

    @Test void historicalCutoffIncludesSignedTimesAndCategorizesAnOmittedOutcome() throws Exception {
        var options=inputs(true);options.put("markers","x,grp");options.put("minprop","0.25");
        var warnings=new ArrayList<String>();
        RSurvivalCutpoint.run(options,tmp,new HashMap<>(),warnings);
        String[] result=Files.readAllLines(tmp.resolve("cutpoints.tsv")).get(1).split("\t");
        assertEquals("10",result[1]);
        assertEquals(4,Double.parseDouble(result[3]));
        assertEquals(2.044528010747189,Double.parseDouble(result[4]),1e-14);
        var candidates=Files.readAllLines(tmp.resolve("candidates.tsv"));
        assertEquals(6,candidates.size());
        var groups=Files.readAllLines(tmp.resolve("groups.tsv"));
        assertEquals("x\t11\t11\thigh\tfalse",groups.get(11));
        assertEquals("x\t12\t12\tNA\tfalse",groups.get(12));
        assertTrue(warnings.stream().anyMatch(s->s.contains("nonnumeric marker grp")));
    }

    @Test void allCensoredCutpointDiagnosesUnestimableRankScores() throws Exception {
        Path input=tmp.resolve("all-censored.tsv");
        Files.writeString(input,"t\te\tx\n1\t0\t1\n2\t0\t3\n3\t0\t2\n");
        var options=Map.of("input",input.toString(),"time","t","event","e","markers","x");
        IOException failure=assertThrows(IOException.class,()->RSurvivalCutpoint.run(options,tmp,new HashMap<>(),new ArrayList<>()));
        assertTrue(failure.getMessage().contains("zero variance"));
    }

    @Test void adjustedTwoGroupRefitsMatchSurvminer049() throws Exception {
        var options=inputs(false);options.put("group","grp");
        RSurvivalPairwise.run(options,tmp,new HashMap<>(),new ArrayList<>());
        var rows=Files.readAllLines(tmp.resolve("pairs.tsv"));
        double[] p={0.4854988026442823,0.8628574667601333,0.5361213271427635};
        double[] bh={0.8041819907141452,0.8628574667601333,0.8041819907141452};
        assertEquals(4,rows.size());
        for (int i=0;i<3;i++) {
            var fields=rows.get(i+1).split("\t");
            assertEquals(p[i],Double.parseDouble(fields[8]),1e-14);
            assertEquals(bh[i],Double.parseDouble(fields[9]),1e-14);
        }
    }
}
