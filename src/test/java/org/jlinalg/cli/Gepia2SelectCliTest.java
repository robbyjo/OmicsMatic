/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Gepia2SelectCliTest {
    @TempDir Path dir;
    private static final String HEADER="cohort\tx\ty\tn\tr\tp_two_sided\tlog10_p\tstatus\n";

    private int run(String dest, String rows, String families, String... other) throws Exception {
        Path input=dir.resolve("correlations.tsv"), groups=dir.resolve("families.tsv");
        Files.writeString(input,HEADER+rows); Files.writeString(groups,"family\tfeature\n"+families);
        var args = new ArrayList<>(List.of("select","--correlations",input.toString(),"--families",groups.toString(),
                "--target","X","--out",dir.resolve(dest).toString()));
        args.addAll(List.of(other));
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            return Gepia2SelectCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
    private static final String ROWS="C\tX\tA\t40\t-0.8\t0.0001\t-4\tok\n"
            +"C\tB\tX\t40\t0.3\t0.05\t-1.30103\tok\n"
            +"C\tX\tD\t40\t0.3\t0.05\t-1.30103\tok\n"
            +"C\tX\tE\t40\tNA\tNA\tNA\tconstant-y\n";
    private static final String FAMILIES="F\tA\nF\tB\nF\tD\nF\tE\nF\tZ\nG\tQQ\n";

    @Test void highestSignedCorrelationRetainsEveryTieAndReportsCoverage() throws Exception {
        assertEquals(0,run("signed",ROWS,FAMILIES));
        String selected=Files.readString(dir.resolve("signed/selected.tsv"));
        assertTrue(selected.contains("C\tF\tX\tB\t40\t0.3\t0.05\t-1.30103\tpartial\t2"));
        assertTrue(selected.contains("C\tF\tX\tD\t40\t0.3\t0.05\t-1.30103\tpartial\t2"));
        assertTrue(Files.readString(dir.resolve("signed/families.tsv")).contains("C\tF\t5\t3\t1\t1\t2\tpartial"));
        assertTrue(Files.readString(dir.resolve("signed/families.tsv")).contains("C\tG\t1\t0\t1\t0\t0\tunavailable"));
        assertTrue(Files.readString(dir.resolve("signed/WARNINGS.md")).contains("incomplete") ||
                   Files.readString(dir.resolve("signed/WARNINGS.md")).contains("undefined"));
        assertEquals(0,run("magnitude",ROWS,FAMILIES,"--criterion","highest-absolute-r"));
        assertTrue(Files.readString(dir.resolve("magnitude/selected.tsv")).contains("C\tF\tX\tA\t40\t-0.8"));
    }

    @Test void rejectsAmbiguousAndInvalidReports() throws Exception {
        assertEquals(2,run("duplicate",ROWS+ROWS,FAMILIES));
        assertEquals(2,run("badR",ROWS.replace("-0.8","-1.8"),FAMILIES));
        assertEquals(2,run("badFamily",ROWS,"F\tX\n"));
        assertEquals(3,run("absent",ROWS.replace("\tX\t","\tY\t"),FAMILIES));
        assertFalse(Files.exists(dir.resolve("duplicate/selected.tsv")));
    }

    @Test void selectsLeastNegativeForAllNegativeFamilyAndPreservesMissingP() throws Exception {
        String rows="C\tX\tA\t50\t-0.6\t0\t-400\tok\nC\tX\tB\tNA\t-0.3\tNA\tNA\tok\n";
        assertEquals(0,run("negative",rows,"F\tA\nF\tB\n"));
        assertTrue(Files.readString(dir.resolve("negative/selected.tsv")).contains("B\tNA\t-0.3\tNA\tNA\tcomplete\t1"));
    }
}
