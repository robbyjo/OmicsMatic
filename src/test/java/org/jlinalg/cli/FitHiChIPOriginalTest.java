/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FitHiChIPOriginalTest {
    @TempDir Path temp;
    private int run(String... args) {
        try(var io=new PrintStream(new ByteArrayOutputStream())){return FitHiChIPOriginal.run("call-original",args,io,io);}
    }
    @Test void alwaysPassesPlainPositiveDecimalsToTheOriginalFilter() {
        assertEquals("0.01",FitHiChIPOriginal.plainFdr(0.01));
        assertEquals("0.00001",FitHiChIPOriginal.plainFdr(1e-5));
        assertEquals("0.00000000000000000001",FitHiChIPOriginal.plainFdr(1e-20));
        assertEquals("1",FitHiChIPOriginal.plainFdr(1));
        for (double value : new double[]{0,-0.1,1.1,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,()->FitHiChIPOriginal.plainFdr(value));
    }
    @Test void documentsStudyAndAllForegrounds(){
        assertEquals(0,run("--help"));
        assertTrue(FitHiChIPOriginal.HELP.contains("peak/nonpeak"));
        assertTrue(FitHiChIPOriginal.HELP.contains("--release"));
    }
    @Test void requiresExactlyOneContactSource() throws Exception {
        var out=temp.resolve("both");
        assertEquals(2,run("--map","x","--contacts","y","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("exactly one"));
    }
    @Test void refusesInvalidTestingRangeBeforeCallingRuntime() throws Exception {
        var out=temp.resolve("bad");
        assertEquals(2,run("--map","m","--min-distance","2000","--max-distance","1000","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--max-distance"));
    }
    @Test void missingInputsAreActionableAndAtomic() throws Exception {
        Path out=temp.resolve("absent");
        assertEquals(3,run("--map",temp.resolve("missing.cool").toString(),"--peaks","peaks","--chrom-sizes","sizes","--out",out.toString()));
        assertFalse(Files.exists(out.resolve("products.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("missing.cool"));
    }
    @Test void rejectsUnsuitableBackground() throws Exception {
        var out=temp.resolve("bg");
        assertEquals(2,run("--map","m","--interaction-type","2","--background","strict","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("peak/all"));
    }
}
