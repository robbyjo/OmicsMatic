/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PcaProjectionTablesTest {
    @TempDir Path dir;

    @Test void acceptsCompactOrCompleteSpectrum() throws Exception {
        for (String input:new String[]{"component\tsingular\nPC1\t4\nPC2\t3\n",
                "component\tsingular\tproportion\nPC1\t4\t0.6\nPC2\t3\t0.3375\n"}) {
            var file=Files.writeString(dir.resolve("s.tsv"),input);
            assertArrayEquals(new double[]{4,3},PcaProjectionTables.spectrum(file));
        }
    }

    @Test void refusesInconsistentAxesAndProportions() throws Exception {
        for (String input:new String[]{"PC1\t2\t0.4\nPC2\t4\t0.6\n","PC1\t2\t0.7\nPC2\t1\t0.4\n",
                "PC1\t2\t0.5\nPC1\t1\t0.25\n","PC2\t2\t0.8\n","PC1\t2\t-1\n","PC1\t2\tNaN\n",""}) {
            var file=Files.writeString(dir.resolve("s.tsv"),"component\tsingular\tproportion\n"+input);
            assertThrows(IOException.class,()->PcaProjectionTables.spectrum(file));
        }
    }
}
