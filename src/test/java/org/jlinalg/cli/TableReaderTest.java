/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TableReaderTest {
    @TempDir Path tmp;
    @Test void validatesReaderBeforeExecution() {
        for (var opts:List.of(Map.of("reader","unknown"),Map.of("reader","readr","sheet","A"),
                Map.of("reader","readxl","sheet"," ")))
            assertThrows(IOException.class,()->TableReader.run(tmp,tmp,opts,new HashMap<>(),new ArrayList<>()));
    }
    @Test void missingRuntimeReportsAction() throws Exception {
        Path file=Files.writeString(tmp.resolve("f"),"id\n1\n");
        var opts=Map.of("reader","readr","rscript",tmp.resolve("none").toString());
        var ex=assertThrows(VariantScoreAnalysis.Unavailable.class,
                ()->TableReader.run(file,tmp,opts,new HashMap<>(),new ArrayList<>()));
        assertTrue(ex.getMessage().contains("executable"));
        assertFalse(Files.exists(tmp.resolve("table.tsv")));
    }
}
