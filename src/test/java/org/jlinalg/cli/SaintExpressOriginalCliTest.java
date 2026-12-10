/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SaintExpressOriginalCliTest {
    @TempDir Path root;

    private int run(String name, String... options) throws Exception {
        Path inter = Files.writeString(root.resolve("inter.dat"),"R1\tB\tP\t7\nC1\tIgG\tP\t1\n");
        Path prey = Files.writeString(root.resolve("prey.dat"),"P\t50\tGENE\n");
        Path bait = Files.writeString(root.resolve("bait.dat"),"R1\tB\tT\nC1\tIgG\tC\n");
        var args = new ArrayList<>(List.of("--interactions",inter.toString(),"--prey",prey.toString(),
                "--bait",bait.toString(),"--out",root.resolve(name).toString(),"--binary",root.resolve("missing-spc").toString()));
        args.addAll(List.of(options));
        return SaintExpressOriginalCli.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void validatesOriginalNumericSettingsBeforeRuntimeDiscovery() throws Exception {
        assertEquals(2,run("zero","--frequency","0"));
        assertEquals(2,run("one","--frequency","1"));
        assertEquals(2,run("nan","--frequency","NaN"));
        assertEquals(2,run("counts","--ncounts","0"));
        assertEquals(2,run("controls","--ncontrols","-1"));
        assertFalse(Files.exists(root.resolve("zero/list.txt")));
    }

    @Test void missingExecutableSkipsWithSpecificInstallHelp() throws Exception {
        assertEquals(3,run("absent"));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(root.resolve("absent/list.txt")));
    }

    @Test void malformedTopologyIsAnInputFailureEvenWithoutRuntime() throws Exception {
        assertEquals(3,run("missingTerms","--known-interactions",root.resolve("absent-terms").toString()));
        assertTrue(Files.readString(root.resolve("missingTerms/WARNINGS.md")).contains("Missing --known-interactions"));
        Path known=Files.writeString(root.resolve("known.tsv"),"term\tmembers\none-column-only\n");
        assertEquals(2,run("terms","--known-interactions",known.toString()));
        assertTrue(Files.readString(root.resolve("terms/WARNINGS.md")).contains("term ID"));
    }

    @Test void checksExactPairSetAndPreservesOriginalNonfiniteLogOdds() throws Exception {
        Path result=root.resolve("list.txt");
        String header=SaintExpressOriginalCli.HEADER+"\n";
        String row="B\tP\tGENE\t0\t0\t0\t1\t0\t0\t0\t0\t0\t0\t-inf\t0\t0.5\t\n";
        Files.writeString(result,header+row);
        assertEquals(0,SaintExpressOriginalCli.validateResults(result,new HashSet<>(Set.of("B\tP"))));
        Files.writeString(result,header+row+row);
        assertThrows(IOException.class,()->SaintExpressOriginalCli.validateResults(result,new HashSet<>(Set.of("B\tP"))));
        Files.writeString(result,header);
        assertThrows(IOException.class,()->SaintExpressOriginalCli.validateResults(result,new HashSet<>(Set.of("B\tP"))));
    }
}
