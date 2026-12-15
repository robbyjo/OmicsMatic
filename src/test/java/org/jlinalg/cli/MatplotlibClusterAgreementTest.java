/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatplotlibClusterAgreementTest {
    @TempDir Path dir;

    private int run(Path src,String dst,String... extra) {
        var args=new ArrayList<>(List.of("matplotlib","cluster-agreement","--no-config","--no-log",
                "--input",src.toString(),"--out",dir.resolve(dst).toString()));
        args.addAll(List.of(extra));
        var msg=new PrintStream(new ByteArrayOutputStream());
        return JLinAlgCli.run(args.toArray(String[]::new),msg,msg);
    }

    @Test void normalEntryPreservesRowsPartitionsAndNegativeAgreement() throws Exception {
        Path f=Files.writeString(dir.resolve("clusters.tsv"),"K10\tcell\tK15\tpermuted\n"
                +"a\t1\tx\tb\na\t2\ty\tb\nb\t3\tx\ta\nb\t4\ty\ta\n");
        assertEquals(0,run(f,"out","--id","cell"));
        assertEquals(List.of("x\ty\tvalue","K10\tK10\t1.0","K15\tK10\t-0.5","permuted\tK10\t1.0",
                "K10\tK15\t-0.5","K15\tK15\t1.0","permuted\tK15\t-0.5",
                "K10\tpermuted\t1.0","K15\tpermuted\t-0.5","permuted\tpermuted\t1.0"),
                Files.readAllLines(dir.resolve("out/agreement.tsv")));
    }

    @Test void warnsOnFewerThanTwoObservationsAndMatchesDegenerateConvention() throws Exception {
        for (int n=0;n<=1;n++) {
            Path f=Files.writeString(dir.resolve(n+".tsv"),"cell\tall\tsingletons\n"+(n==0 ? "" : "C1\tone\tz\n"));
            assertEquals(0,run(f,"out"+n));
            assertTrue(Files.readString(dir.resolve("out"+n+"/WARNINGS.md")).contains("Fewer than two"));
            assertTrue(Files.readAllLines(dir.resolve("out"+n+"/agreement.tsv")).subList(1,5)
                    .stream().allMatch(v->v.endsWith("\t1.0")));
        }
        assertEquals(1,MatplotlibClusterAgreement.adjustedRand(6,6,6,6));
        assertEquals(1,MatplotlibClusterAgreement.adjustedRand(6,0,0,0));
        assertEquals(0,MatplotlibClusterAgreement.adjustedRand(6,6,0,0));
    }

    @Test void validatesMissingAssignmentsDuplicateIdsAndMissingFiles() throws Exception {
        Path duplicate=Files.writeString(dir.resolve("dups.tsv"),"cell\tK10\nA\ta\nA\tb\n");
        Path incomplete=Files.writeString(dir.resolve("incomplete.tsv"),"cell\tK10\tK20\nA\ta\t\n");
        assertEquals(2,run(duplicate,"duplicate"));
        assertEquals(2,run(incomplete,"incomplete"));
        assertEquals(3,run(dir.resolve("absent.tsv"),"absent"));
        for (String key:List.of("duplicate","incomplete","absent")) {
            assertTrue(Files.isRegularFile(dir.resolve(key+"/WARNINGS.md")));
            assertFalse(Files.exists(dir.resolve(key+"/agreement.tsv")));
        }
    }

    @Test void largePairProductsAvoidLongOverflow() {
        long total=1_999_999_999_000_000_000L;
        long same=999_999_999_000_000_000L;
        assertEquals(1.0,MatplotlibClusterAgreement.adjustedRand(total,same,same,same));
        assertEquals(0.0,MatplotlibClusterAgreement.adjustedRand(total,total,same,same));
    }
}
