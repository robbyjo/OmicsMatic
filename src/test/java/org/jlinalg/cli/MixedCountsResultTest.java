/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MixedCountsResultTest {
    @TempDir Path tmp;

    @Test void validatesLikelihoodAgainstBothModels() throws Exception {
        var red=List.of("reduced","40","3","-50");
        var full=List.of("full","40","5","-47");
        MixedCountsResult.validateLrt(red,full,List.of("6","2",String.valueOf(Math.exp(-3))));
        for (var wrong:List.of(List.of("6","2","0.1"),List.of("6","1","0.05"),List.of("2","2","0.05")))
            assertThrows(IOException.class,()->MixedCountsResult.validateLrt(red,full,wrong));
    }

    @Test void rejectsInvalidProbabilitiesAndSchema() throws Exception {
        for (String contents:List.of("term\tp\nx\t1.1\n","term\tp\nx\tNA\n","term\tp\nx\tNaN\n",
                "term\tp\n","term\tq\nx\t0.5\n","term\tp\nx\t-1\n")) {
            var file=Files.writeString(tmp.resolve("data.tsv"),contents);
            assertThrows(IOException.class,()->MixedCountsResult.read(file,"term p"));
        }
    }

    @Test void allowsAsymptoticDegreesOnlyInDf() throws Exception {
        var file=Files.writeString(tmp.resolve("asymptotic.tsv"),"df\tp\nInf\t0.01\n");
        assertEquals(1,MixedCountsResult.read(file,"df p").size());
        Files.writeString(file,"df\tp\n5\tInf\n");
        assertThrows(IOException.class,()->MixedCountsResult.read(file,"df p"));
    }
}
