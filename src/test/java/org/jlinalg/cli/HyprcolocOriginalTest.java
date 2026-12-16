/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HyprcolocOriginalTest {
    @TempDir Path tmp;

    private Map<String,String> files() throws IOException {
        var input=Files.writeString(tmp.resolve("input.tsv"),"variant\tA\tB\nr1\t2\t3\nr2\t3\t4\n");
        return new HashMap<>(Map.of("betas",input.toString(),"ses",input.toString()));
    }

    @Test void unavailableInputOrLibraryHasRecoveryAction() throws IOException {
        var args=files();
        args.put("r-library",tmp.resolve("absent").toString());
        var e=assertThrows(VariantScoreAnalysis.Unavailable.class,
                ()->HyprcolocOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("Restore"));
        args.remove("r-library");
        args.put("ses",tmp.resolve("unavailable.tsv").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,
                ()->HyprcolocOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
    }

    @Test void invalidSelectionAndPriorFailBeforeRLaunch() throws IOException {
        var args=files();
        args.put("selection","arbitrary");
        assertThrows(IOException.class,()->HyprcolocOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
        args.remove("selection");
        for(String q:new String[]{"0","1","-0.1","1.01"}) {
            args.put("prior-2",q);
            assertThrows(IOException.class,()->HyprcolocOriginal.run(args,tmp,new HashMap<>(),new ArrayList<>()));
        }
        assertFalse(Files.exists(tmp.resolve("results.tsv")));
    }

    @Test void scoreTablesPreserveQuotedLabelsAndAllowNoReturnedScores() throws IOException {
        Path p=tmp.resolve("scores.tsv");
        String header="iteration\tvariant\tprobability\n";
        Files.writeString(p,header+"1\t\""+"rs\"\"one"+"\"\t1.0\n");
        HyprcolocOriginal.validateOutput(p,1,"probability");
        Files.writeString(p,header);
        HyprcolocOriginal.validateOutput(p,0,"probability");
        assertThrows(IOException.class,()->HyprcolocOriginal.validateOutput(p,1,"probability"));
    }

    @Test void partiallyWrittenResultsAndMistypedHeadersFail() throws IOException {
        Path p=tmp.resolve("results.tsv");
        Files.writeString(p,"iteration\ttraits\tposterior_prob\n1\tA, B\n");
        assertThrows(IOException.class,()->HyprcolocOriginal.validateOutput(p,1,"traits"));
        Files.writeString(p,"iteration\tmarker\tprobability\n");
        assertThrows(IOException.class,()->HyprcolocOriginal.validateOutput(p,0,"probability"));
        Files.writeString(p,"iteration\ttraits\n");
        assertThrows(IOException.class,()->HyprcolocOriginal.validateOutput(p,0,"traits"));
    }
}
