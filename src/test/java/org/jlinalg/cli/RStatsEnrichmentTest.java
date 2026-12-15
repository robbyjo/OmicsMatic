/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RStatsEnrichmentTest {
    @TempDir Path temp;
    private Path call(String operation,String content,int expected,String... more) throws Exception {
        Path input=Files.createTempFile(temp,"counts-",".tsv"), out=temp.resolve(UUID.randomUUID().toString());
        Files.writeString(input,content);
        var args=new ArrayList<>(List.of(operation,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(more));
        assertEquals(expected,RStatsCli.run(args.toArray(String[]::new),System.out,System.err));
        return out;
    }

    @Test void exactOverlapIncludesObservedCountAndKeepsDegenerateTerms() throws Exception {
        var dir=call("enrich","family\tid\tuniverse\tselected\tannotated\toverlap\nF\tboth\t4\t2\t2\t2\nF\tnone\t4\t2\t0\t0\n",0);
        try(var result=AnalysisFileSupport.open(dir.resolve("enrichment.tsv"),"p","p_bh","p_bonferroni")) {
            var rows=result.getRecords();
            assertEquals(1.0/6,Double.parseDouble(rows.get(0).get("p")),1e-14);
            assertEquals(1.0/3,Double.parseDouble(rows.get(0).get("p_bh")),1e-14);
            assertEquals(1.0/3,Double.parseDouble(rows.get(0).get("p_bonferroni")),1e-14);
            assertEquals(1,Double.parseDouble(rows.get(1).get("p")),0);
        }
    }

    @Test void interleavedFamiliesRetainTiesAndMissingRows() throws Exception {
        var dir=call("p-adjust","family\tid\tp\nA\tx\t.01\nB\tx\t.3\nA\tx\tNA\nA\tx\t.02\nB\tx\t.3\n",0,"--method","BH");
        try(var result=AnalysisFileSupport.open(dir.resolve("adjusted.tsv"),"p_adjusted")) {
            var rows=result.getRecords();
            assertEquals(5,rows.size());
            assertEquals(.02,Double.parseDouble(rows.get(0).get("p_adjusted")),1e-14);
            assertEquals(.3,Double.parseDouble(rows.get(1).get("p_adjusted")),1e-14);
            assertEquals("NA",rows.get(2).get("p_adjusted"));
            assertEquals(.02,Double.parseDouble(rows.get(3).get("p_adjusted")),1e-14);
        }
    }

    @Test void infeasibleIntersectionFailsBeforeAdmittingResults() throws Exception {
        var dir=call("enrich","family\tid\tuniverse\tselected\tannotated\toverlap\nA\tx\t10\t8\t7\t2\n",2);
        assertFalse(Files.exists(dir.resolve("enrichment.tsv")));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Incompatible"));
    }

    @Test void missingRExecutableSkipsTestAndGivesAnAction() throws Exception {
        var dir=call("cor-original","x\ty\n1\t2\n",3,"--x","x","--y","y","--rscript",temp.resolve("absent-R").toString());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("results.tsv")));
    }
}
