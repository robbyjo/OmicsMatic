/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class NanoSeqPipelineTest {
    @TempDir Path temp;

    @Test void stageArgumentsKeepIndependentScientificThresholds() throws Exception {
        Path p=Files.writeString(temp.resolve("settings.tsv"),"cov\t-w\t100\nvar\t-c\t0\nindel\t-c\t0.02\nindel\t--t3\t136\n");
        var args=NanoSeqPipeline.settings(p,Set.of("cov","var","indel"));
        assertEquals(List.of("--win","100"),args.get("cov"));
        assertEquals(List.of("-c","0"),args.get("var"));
        assertEquals(List.of("-c","0.02","--t3","136"),args.get("indel"));
        assertThrows(IOException.class,()->NanoSeqPipeline.settings(p,Set.of("cov","var")));
        Files.writeString(p,"cov\t-w\t100\ncov\t--win\t100\n");
        assertThrows(IOException.class,()->NanoSeqPipeline.settings(p,Set.of("cov")));
    }

    @Test void sourceCompletionMarkersNeedMatchingScientificProducts() throws Exception {
        Files.writeString(temp.resolve("nfiles"),"2\n");
        Files.writeString(temp.resolve("1.done"),"");
        Files.writeString(temp.resolve("2.done"),"");
        Files.writeString(temp.resolve("1.var"),"Coverage\t3\n");
        assertEquals(2,NanoSeqPipeline.parts(temp));
        assertThrows(IOException.class,()->NanoSeqPipeline.checkpoint(temp,2,".var"));
        // The source represents a genuine empty partition with an empty caller file and a done marker.
        Files.writeString(temp.resolve("2.var"),"");
        assertDoesNotThrow(()->NanoSeqPipeline.checkpoint(temp,2,".var"));
    }
}
