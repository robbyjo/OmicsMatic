/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ProphetCliTest {
    @TempDir Path dir;

    @Test void missingBinarySkipsWithActionAndWithholdsResults() throws Exception {
        Path output=dir.resolve("out");
        String[] args={"--mode","protein","--pool","separate","--philosopher",dir.resolve("absent").toString(),"--out",output.toString()};
        assertEquals(3, ProphetCli.run(args,System.out,System.err));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Philosopher 4.2.2"));
        assertFalse(Files.exists(output.resolve("results")));
    }

    @Test void rejectsInvalidProbabilitiesAndRecognizesPriorValidation() throws Exception {
        Path xml=dir.resolve("search.xml");
        Files.writeString(xml,"<msms_pipeline_analysis><analysis_summary analysis='percolator'/></msms_pipeline_analysis>");
        assertTrue(ProphetXml.inspect(xml).otherValidation());
        Files.writeString(xml,"<protein_summary><protein_group probability='NaN'/></protein_summary>");
        assertThrows(IOException.class,()->ProphetXml.inspect(xml));
    }
}
