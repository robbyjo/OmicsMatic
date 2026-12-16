/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PlsRglmCliTest {
    @TempDir Path tmp;
    private static final String S = "id\toutcome\tPRSa\tPRSb\na\t0\t0\t2\nb\t1\t2\t1\nc\t0\t5\t3\nd\t0\t3\t2\ne\t1\t3\t0\nf\t1\t4\t7\n";
    private static final String C = "id\tage\nf\t75\na\t60\nb\t65\nc\t49\nd\t65\ne\t70\n";

    private void check(String scores, String cov, int k, int code, String diagnostic) throws Exception {
        Path d = Files.createTempDirectory(tmp,"case");
        Path a = Files.writeString(d.resolve("scores"),scores);
        Path b = Files.writeString(d.resolve("covariates"),cov);
        Path dest = d.resolve("result");
        String[] args = {"--input",a.toString(),"--covariates",b.toString(),"--out",dest.toString(),
                "--max-components",String.valueOf(k),"--rscript",d.resolve("missing").toString()};
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,PlsRglmCli.run(args,log,log),bytes::toString);
        }
        String warning = Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(warning.contains(diagnostic),warning);
        assertTrue(bytes.toString().contains(code==3 ? "SKIP3":"FAIL2"));
        for (String product : List.of("results.tsv","components.tsv","numeric.tsv","aic.tsv"))
            assertFalse(Files.exists(dest.resolve(product)));
    }

    @Test void validatesBothGroups() throws Exception {
        check(S.replace("a\t0","a\t2"),C,2,2,"binary");
        check(S.replaceAll("(?m)^([a-f])\\t1","$1\t0"),C,2,2,"both outcome");
    }

    @Test void matchesSampleSetsAndNames() throws Exception {
        check(S,C.replace("f\t75","q\t75"),2,2,"ID sets");
        check(S,C+"d\t91\n",2,2,"Duplicate ID");
        check(S,C.replace("age","PRSa"),2,2,"distinct");
        check(S,C.replace("75","NaN"),2,2,"finite");
    }

    @Test void checksDimensionsBeforeRuntime() throws Exception {
        check(S,C,3,2,"Reduce");
        check(S,C,0,2,"positive");
        check(S,C,2,3,"Restore");
    }
}
