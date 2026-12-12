/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.jlinalg.stats.NumpyPolyfit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NumpyPolyfitTest {
    @TempDir Path tmp;

    @Test void scaledMinimumNormFitMatchesRankDeficientDesign() {
        var fit = NumpyPolyfit.fit(new double[]{2, 2, 2}, new double[]{3, 4, 5});
        assertEquals(1, fit.rank());
        assertEquals(1, fit.slope(), 1e-14);
        assertEquals(2, fit.intercept(), 1e-14);
        assertNull(fit.residualSumSquares());
        var single = NumpyPolyfit.fit(new double[]{-2}, new double[]{8});
        assertEquals(-2, single.slope(), 1e-14);
        assertEquals(4, single.intercept(), 1e-14);
        assertEquals(1, single.singularValues().length);
        assertThrows(IllegalArgumentException.class, () -> NumpyPolyfit.fit(new double[]{0}, new double[]{3}));
    }

    @Test void nonfiniteResponsePreservesTheDesignDiagnostics() {
        var fit = NumpyPolyfit.fit(new double[]{-2}, new double[]{Double.POSITIVE_INFINITY});
        assertEquals(1, fit.rank());
        assertTrue(Double.isNaN(fit.slope()) && Double.isNaN(fit.intercept()));
        assertNull(fit.residualSumSquares());
        var overdetermined = NumpyPolyfit.fit(new double[]{1, 2, 3}, new double[]{1, Double.NaN, 3});
        assertEquals(2, overdetermined.rank());
        assertTrue(Double.isNaN(overdetermined.residualSumSquares()));
    }

    @Test void fullRankFitIncludesResidualAndRelativeRankCutoff() {
        var fit = NumpyPolyfit.fit(new double[]{-1, 0, 1}, new double[]{3, 1, 7});
        assertEquals(2, fit.rank());
        assertEquals(2, fit.slope(), 1e-14);
        assertEquals(11.0/3, fit.intercept(), 1e-14);
        assertEquals(32.0/3, fit.residualSumSquares(), 1e-13);
        assertEquals(3*Math.ulp(1.0), fit.rcond());
    }

    @Test void dispatchedCommandGroupsInterleavedSeriesAndReportsAnUnavailableInput() throws Exception {
        Path input = tmp.resolve("points.tsv");
        Files.writeString(input, "series\tx\ty\nb\t2\t3\na\t1\t4\nb\t2\t5\na\t2\t6\n");
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            Path out = tmp.resolve("fit");
            assertEquals(0, JLinAlgCli.run(new String[]{"numpy","polyfit","--input",input.toString(),"--out",
                    out.toString(),"--no-config","--no-log"}, log, log));
            var rows = Files.readAllLines(out.resolve("fits.tsv"));
            assertEquals(3, rows.size());
            assertTrue(rows.get(1).startsWith("b\t2\t"));
            assertTrue(rows.get(2).startsWith("a\t2\t"));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("RankWarning for b"));
            assertEquals(3, JLinAlgCli.run(new String[]{"numpy","polyfit","--input",tmp.resolve("absent.tsv").toString(),
                    "--out",tmp.resolve("skip").toString(),"--no-config","--no-log"}, log, log));
        }
    }
    @Test void illConditionedFitAndMissingOriginalHaveActionableWarnings() throws Exception {
        Path input = tmp.resolve("large-offset.tsv");
        Files.writeString(input, "series\tx\ty\nage\t10000000001\t4\nage\t10000000002\t5\nage\t10000000003\t7\n");
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            Path nativeOut = tmp.resolve("offset-fit");
            assertEquals(0, JLinAlgCli.run(new String[]{"numpy","polyfit","--input",input.toString(),"--out",
                    nativeOut.toString(),"--no-config","--no-log"},log,log));
            assertTrue(Files.readString(nativeOut.resolve("WARNINGS.md")).contains("Ill-conditioned fit for age"));
            Path unavailable = tmp.resolve("no-interpreter");
            assertEquals(3, JLinAlgCli.run(new String[]{"numpy","polyfit","--input",input.toString(),"--out",
                    unavailable.toString(),"--python",tmp.resolve("missing-python").toString(),"--no-config","--no-log"},log,log));
            assertTrue(Files.readString(unavailable.resolve("WARNINGS.md")).contains("numpy==1.24.4"));
        }
    }
}
