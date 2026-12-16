/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HaploviewOriginalTest {
    @TempDir Path temp;
    private static final String LD="L1\tL2\tD'\tLOD\tr^2\tCIlow\tCIhi\tDist\tT-int\n";

    @Test void colorsAndLabelsAreIndependent() {
        var opts=HaploviewOriginal.settings(Map.of("color","standard","values","rsq","map","both","blocks","gabriel","block-maf","0.05"));
        assertTrue(opts.containsAll(List.of("-dprime","-check","-png","-svg","-ldcolorscheme","DEFAULT","-ldvalues","RSQ","GAB","-blockMAFThresh")));
        assertFalse(HaploviewOriginal.settings(Map.of()).contains("-png"));
        assertFalse(HaploviewOriginal.settings(Map.of("map","none")).contains("-svg"));
    }

    @Test void invalidOrBypassedThresholdsAreReported() {
        assertThrows(IllegalArgumentException.class,()->HaploviewOriginal.settings(Map.of("min-maf",".501")));
        assertThrows(IllegalArgumentException.class,()->HaploviewOriginal.settings(Map.of("skip-checks","true","min-maf",".4")));
        assertThrows(IllegalArgumentException.class,()->HaploviewOriginal.settings(Map.of("strong-low-ci",".65","blocks","spine")));
        assertThrows(IllegalArgumentException.class,()->HaploviewOriginal.settings(Map.of("values","r2")));
    }

    @Test void genuineTableColumnOrderAndUndefinedPairsAreRetained() throws IOException {
        Path p=temp.resolve("result.LD");
        String original=LD+"a\tb\t1.0\t25.81\t1.0\t0.92\t1.0\t497\t127.18\n"
                +"a\tc\tNaN\t0.0\tNaN\t0\t0\t700\t-\n";
        Files.writeString(p,original);var m=new HashMap<String,Object>();var w=new ArrayList<String>();
        HaploviewOriginal.checkTable(p,m,w);
        assertEquals(2L,m.get("ld_pairs"));assertEquals(1L,m.get("finite_r_squared_pairs"));
        assertEquals(1,w.size());assertEquals(original,Files.readString(p));
    }

    @Test void omittedOrMalformedNumericalOutputNeverSucceeds() throws IOException {
        Path p=temp.resolve("result.LD");
        Files.writeString(p,LD);
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->HaploviewOriginal.checkTable(p,new HashMap<>(),new ArrayList<>()));
        Files.writeString(p,LD+"a\tb\t0.0\n");
        assertThrows(IOException.class,()->HaploviewOriginal.checkTable(p,new HashMap<>(),new ArrayList<>()));
    }

    @Test void missingRuntimeHasActionableNoResult() throws IOException {
        Path out=temp.resolve("result");
        try (var log=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(3,HaploviewOriginal.run(new String[]{"--runtime-version","4.2","--out",out.toString()},log,log));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--jar"));
        assertFalse(Files.exists(out.resolve("result.LD")));
    }
}
