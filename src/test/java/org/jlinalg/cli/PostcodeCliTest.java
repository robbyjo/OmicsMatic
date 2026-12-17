/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class PostcodeCliTest {
    @TempDir Path root;
    static final String HEADER="spot\tx\ty\tAmber\tBlue\tbackground\tinfeasible";
    private Path run(int expected,String... args) throws Exception {
        var messages=new ByteArrayOutputStream();
        try (var output=new PrintStream(messages,true,StandardCharsets.UTF_8)) {
            int status=PostcodeCli.run(args,output,output);
            assertEquals(expected,status,messages.toString(StandardCharsets.UTF_8));
        }
        Path out=root.resolve("result");
        if (expected!=0) {
            String marker=expected==2?"FAIL2":"SKIP3";
            assertTrue(messages.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
            assertFalse(Files.exists(out.resolve("calls.tsv")));
            assertFalse(Files.exists(out.resolve("posterior.tsv")));
        }
        return out;
    }

    private Path posterior(String text,String threshold,int expected) throws Exception {
        Path file=Files.writeString(root.resolve("probabilities.tsv"),text);
        return run(expected,"call","--posterior",file.toString(),"--threshold",threshold,
                "--out",root.resolve("result").toString());
    }

    @Test void strictCutoffAndSpecialClasses() throws Exception {
        Path out=posterior(HEADER+"\tnan\n"
                +"1\t0\t2\t.60\t.4\t0\t0\t0\n"
                +"2\t-4\t3.2\t.02\t.6001\t.3\t.0799\t0\n"
                +"3\t0\t0\t.0\t.1\t.9\t0\t0\n"
                +"4\t1\t0\t.0\t.1\t.1\t.8\t0\n"
                +"5\t10\t0\t0\t0\t0\t0\t1\n","0.6",0);
        assertEquals(List.of("spot\tx\ty\twinner\tprobability\tstatus\taccepted",
                "1\t0\t2\tAmber\t0.6\tbelow_or_equal\tfalse",
                "2\t-4\t3.2\tBlue\t0.6001\taccepted\ttrue",
                "3\t0\t0\tbackground\t0.9\tbackground\tfalse",
                "4\t1\t0\tinfeasible\t0.8\tinfeasible\tfalse",
                "5\t10\t0\tnan\t1.0\tnan\tfalse"), Files.readAllLines(out.resolve("calls.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 upstream nan"));
    }

    @Test void tiesFollowInputOrder() throws Exception {
        Path out=posterior(HEADER+"\ns\t0\t1\t.5\t.5\t0\t0\n",".4",0);
        assertTrue(Files.readString(out.resolve("calls.tsv")).contains("Amber\t0.5\taccepted\ttrue"));
    }

    @Test void allRejectedIsAWarning() throws Exception {
        Path out=posterior(HEADER+"\ns\t0\t1\t0\t1\t0\t0\n","1",0);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No target passed"));
    }

    @ParameterizedTest @ValueSource(strings={
        "", "s\t0\t0\t1\t0\t0", "s\t0\t0\t1\t0\t0\t0\t0", "s\t0\tNaN\t1\t0\t0\t0",
        "s\t0\t0\t1\t0\t0\t0\ns\t1\t1\t0\t1\t0\t0", "\t0\t0\t1\t0\t0\t0",
        "s\t0\t0\t.5\t.1\t0\t0", "s\t0\t0\t-0.2\t.8\t.2\t.2",
        "s\t0\t0\tNaN\t1\t0\t0", "s\t0\t0\tInfinity\t0\t0\t0"
    }) void rejectInvalidRowOrPartialTable(String body) throws Exception {
        posterior(HEADER+"\n"+body+"\n",".6",2);
    }

    @ParameterizedTest @ValueSource(strings={
        "spot\tx\ty\tAmber\tAmber\tbackground\tinfeasible",
        "spot\tx\ty\tAmber\tBlue\tinfeasible\tbackground",
        "spot\tx\ty\tbackground\tinfeasible",
        "spot\tx\ty\tnan\tBlue\tbackground\tinfeasible",
        "spot\tx\ty\tAmber\tBlue\tbackground\tinfeasible\tnan"
    }) void rejectInvalidColumnsOrFractionalNan(String header) throws Exception {
        String row = header.endsWith("\tnan") ? "s\t0\t0\t.5\t0\t0\t0\t.5" :
                     header.split("\t").length==5 ? "s\t0\t0\t0\t1" : "s\t0\t0\t1\t0\t0\t0";
        posterior(header+"\n"+row+"\n",".6",2);
    }

    @ParameterizedTest @ValueSource(strings={"-1","1.01","NaN"}) void badThreshold(String threshold) throws Exception {
        posterior(HEADER+"\ns\t0\t1\t0\t1\t0\t0\n",threshold,2);
    }

    @Test void missingPrerequisiteSkips() throws Exception {
        run(3,"call","--posterior",root.resolve("missing.tsv").toString(),"--out",root.resolve("result").toString());
    }

    @Test void refusesUnpinnedModel() throws Exception {
        Path f=Files.writeString(root.resolve("data"),"unknown source");
        Path out=run(2,"decode","--spots",f.toString(),"--codebook",f.toString(),"--decoder",f.toString(),
                "--python",root.resolve("missing").toString(),"--out",root.resolve("result").toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("checksum mismatch"));
    }
}
