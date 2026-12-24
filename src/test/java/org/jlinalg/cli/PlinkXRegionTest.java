/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkXRegionTest {
    @TempDir Path root;

    private void panel(String... markers) throws IOException {
        Files.write(root.resolve("x.fam"),List.of("A f 0 0 2 -9","A g 0 0 2 -9","B m 0 0 1 -9","B n 0 0 1 -9"));
        var lines = new ArrayList<String>();
        try (var bed = Files.newOutputStream(root.resolve("x.bed"))) {
            bed.write(new byte[]{0x6c,0x1b,1});
            for (String marker : markers) {
                lines.add(marker + " A G");
                bed.write(0xcc);
            }
        }
        Files.write(root.resolve("x.bim"),lines);
    }

    private Path run(int exit, String scope, String assembly, String... extra) {
        Path result = root.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task","prune","--engine","native","--chromosome-scope",scope,
                "--bfile",root.resolve("x").toString(),"--out",result.toString()));
        if (assembly != null) args.addAll(List.of("--genome-build",assembly));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            assertEquals(exit,PlinkToolsCli.run(args.toArray(String[]::new),stream,stream),messages::toString);
        }
        if (exit != 0) {
            assertTrue(messages.toString().contains("FAIL2"),messages::toString);
            for (String name : List.of("prune.in","prune.out","decisions.tsv"))
                assertFalse(Files.exists(result.resolve(name)));
        }
        return result;
    }

    @Test void checksInclusiveEdgesAndRestoresUnsplitOrder() throws IOException {
        for (String build : List.of("GRCh37","GRCh38")) {
            int left = build.equals("GRCh37") ? 2699520 : 2781479;
            int right = build.equals("GRCh37") ? 154931044 : 155701383;
            panel("X a 0 "+left,"23 b 0 "+(left+1),"X c 0 "+(right-1),"23 d 0 "+right);
            Path byEnd = run(0,"r051",build,"--pair-order","legacy","--window-unit","variants",
                    "--window-size","50","--step-size","5","--r2",".1");
            assertEquals(List.of("a","b","d"),Files.readAllLines(byEnd.resolve("prune.in")));
            assertEquals(List.of("c"),Files.readAllLines(byEnd.resolve("prune.out")));
            Path together = run(0,"r051-joined-par",build);
            assertEquals(List.of("a","b"),Files.readAllLines(together.resolve("prune.in")));
            assertEquals(List.of("c","d"),Files.readAllLines(together.resolve("prune.out")));
            var decisions = new ArrayList<String>();
            try (var rows = PhmTables.open(together.resolve("decisions.tsv"),"SNP","region","conflict_with")) {
                for (var row : rows)
                    decisions.add(row.get("SNP")+" "+row.get("region")+" "+row.get("conflict_with"));
            }
            assertEquals(List.of("a PAR1 NA","b X_NONPAR NA","c X_NONPAR b","d PAR2 a"),decisions);
        }
    }

    @Test void splitXRetainsOriginalChromosomeAndOrder() throws IOException {
        panel("X b 0 5000000","XY a 0 1","25 d 0 155270560","Y ignored 0 10");
        Path out = run(0,"r051-joined-par","GRCh37");
        assertEquals(List.of("b","a"),Files.readAllLines(out.resolve("prune.in")));
        assertEquals(List.of("d"),Files.readAllLines(out.resolve("prune.out")));
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("d\t25\t155270560"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("outside autosomes and X"));
    }

    @Test void rejectsInconsistentChromosomeCodingAndCoordinates() throws IOException {
        for (String marker : List.of("X b 0 0","XY b 0 4000000","25 b 0 154931043","X b 0 155270561")) {
            panel(marker);
            run(2,"r051","GRCh37");
        }
        panel("23 a 0 1000","XY b 0 155270560");
        run(2,"r051","GRCh37");
        panel("23 a 0 1000","1 b 0 10","X c 0 3000");
        run(2,"r051","GRCh37");
        panel("X a 0 156040896");
        run(2,"r051","GRCh38");
    }

    @Test void noImplicitAssemblyOrWindowOverrides() throws IOException {
        panel("1 a 0 10","X b 0 20");
        run(2,"r051",null);
        run(2,"unsupported","GRCh38");
        for (String pair : List.of("--step-size 1","--window-size 100","--window-unit kb","--r2 NaN",
                "--pair-order backward","--maf 0.01","--maf-gt 0.01"))
            run(2,"r051","GRCh38",pair.split(" "));
    }

    @Test void unknownSexIsReportedAndNeverReplacesKnownFounders() throws IOException {
        panel("1 a 0 10","1 b 0 20");
        Path fam = root.resolve("x.fam");
        Files.write(fam,List.of("A f 0 0 2 -9","A g 0 0 2 -9","B m 0 0 0 -9","B n 0 0 0 -9"));
        String warnings = Files.readString(run(0,"r051","GRCh38").resolve("WARNINGS.md"));
        assertTrue(warnings.contains("2 founders with unknown FAM sex"));
        assertTrue(warnings.contains("Only one recorded sex"));
        Files.write(fam,List.of("A f 0 0 2 -9","A g 0 0 0 -9","B m 0 0 0 -9","B n 0 0 0 -9"));
        run(2,"r051","GRCh38");
    }
}
