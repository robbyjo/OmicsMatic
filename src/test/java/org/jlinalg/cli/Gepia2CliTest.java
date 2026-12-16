/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
class Gepia2CliTest {
    @TempDir Path temp;
    final ByteArrayOutputStream bytes=new ByteArrayOutputStream();
    final PrintStream log=new PrintStream(bytes);
    private int call(String name,String x,String... extra) {
        var args=new ArrayList<>(List.of("correlate-original","--genes-x",x,"--genes-y","IFNG",
                "--datasets","SKCM_Tumor","--out",temp.resolve(name).toString()));
        args.addAll(List.of(extra)); return Gepia2Cli.run(args.toArray(String[]::new),log,log);
    }
    @Test void familyAndOperationHelpAreDiscoverable() {
        assertEquals(0,Gepia2Cli.run(new String[]{"--help"},log,log));
        for(String op:List.of("correlate-original","correlate","audit-report","select")) assertTrue(bytes.toString().contains(op));
        bytes.reset();assertEquals(0,Gepia2Cli.run(new String[]{"correlate-original","--help"},log,log));
        assertTrue(bytes.toString().contains("correlation.pdf"));assertEquals(2,Gepia2Cli.run(new String[]{"wrong"},log,log));
    }
    @Test void rejectsInvalidSelectionAndNonSourceMethods() {
        assertEquals(2,call("dup","A,A"));assertEquals(2,call("empty","A,"));
        assertEquals(2,call("reserved","A&B"));assertEquals(2,call("method","A","--method","distance"));
        assertEquals(2,call("normalizer","A","--normalize-y","A,B"));assertEquals(2,call("base","A","--endpoint","test"));
    }
    @Test void unavailableRuntimeOrOfflineCaptureHasAnAction() {
        assertEquals(3,call("missing-python","A","--python",temp.resolve("absent").toString()));
        assertEquals(3,call("missing-library","A","--python-library",temp.resolve("absent").toString()));
        assertEquals(3,call("missing-capture","A","--replay",temp.resolve("absent").toString()));
    }
    @Test void refusesUnknownAndMissingArguments() {
        assertEquals(2,call("badflag","A","--unknown","value"));
        assertEquals(2,Gepia2Cli.run(new String[]{"correlate-original","--genes-x","A","--out",temp.resolve("none").toString()},log,log));
    }
}
