/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import static org.junit.jupiter.api.Assertions.*;

class BoostRfeCliTest {
    @TempDir Path dir;

    private static final String DATA = """
            ensg\tchrom\tbeta\tstandard_error\tpost_mean
            g1\tchr1\t-0.125\t0.25\tNA
            g2\tchr1\t0.25\t0.25\t1
            g3\tchrX\t0.125\t0.25\t2
            g4\tchrX\t0.5\t0.125\t3
            """;

    private void run(int expected, String... args) {
        var text = new ByteArrayOutputStream();
        var stream = new PrintStream(text);
        int code = BoostRfeCli.run(args,stream,stream);
        assertEquals(expected,code,text.toString());
        if (code != 0) assertFalse(text.toString().isBlank());
    }

    @Test void signedEffectsDenseRanksAndEqualTies() throws Exception {
        var input = Files.writeString(dir.resolve("input"),DATA);
        var output = dir.resolve("result");
        run(0,"targets","--input",input.toString(),"--out",output.toString());
        var rows = Files.readAllLines(output.resolve("targets.tsv"));
        assertEquals(List.of("ensg\tchrom\tsigned\tsigned_weight\tmagnitude\tmagnitude_weight",
                "g1\tchr1\t-125.0\t16.0\t1\t1",
                "g2\tchr1\t250.0\t16.0\t2\t1",
                "g3\tchrX\t125.0\t16.0\t1\t1",
                "g4\tchrX\t500.0\t64.0\t3\t1"),rows);
        run(2,"targets","--input",input.toString(),"--out",output.toString());
        assertEquals(rows,Files.readAllLines(output.resolve("targets.tsv")));
    }

    @Test void rejectInvalidGenesBeforeExecution() throws Exception {
        int i = 0;
        for (var raw : List.of(DATA.replace("g3","g1"),DATA.replace("chrX","chr23"),
                DATA.replace("0.25","0"),DATA.replace("0.125","NaN"),DATA.replace("\t3\n","\tbad\n"),
                DATA.replace("post_mean","score"),DATA.replace("0.5\t0.125","0.125\t0.25"))) {
            var input = Files.writeString(dir.resolve("input"),raw);
            var output = dir.resolve("result"+i++);
            run(2,"fit","--input",input.toString(),"--out",output.toString(),"--chromosomes","present",
                    "--python",dir.resolve("absent.exe").toString());
            assertFalse(Files.exists(output.resolve("features.tsv")));
        }
    }

    @Test void missingAndInvalidFolds() throws Exception {
        var input = dir.resolve("input");
        run(3,"targets","--input",input.toString(),"--out",dir.resolve("missing").toString());
        Files.writeString(input,DATA);
        var missing = dir.resolve("absent.exe").toString();
        run(2,"fit","--input",input.toString(),"--out",dir.resolve("subset").toString(),"--python",missing);
        run(2,"fit","--input",input.toString(),"--out",dir.resolve("invalid").toString(),"--python",missing,
                "--chromosomes","present","--minimum","2");
        var skipped = dir.resolve("no-python");
        run(3,"fit","--input",input.toString(),"--out",skipped.toString(),"--python",missing,
                "--chromosomes","present");
        assertTrue(Files.isRegularFile(skipped.resolve("analysis-status.json")));
        assertFalse(Files.exists(skipped.resolve("features.tsv")));
    }
}
