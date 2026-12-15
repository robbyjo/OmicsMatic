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

final class GeneOverlapCliTest {
    @TempDir Path dir;

    private String input(String name, String data) throws Exception {
        return Files.writeString(dir.resolve(name),data).toString();
    }

    private int run(String mode, String destination, String... options) {
        var args = new ArrayList<>(List.of(mode,"--out",dir.resolve(destination).toString()));
        args.addAll(List.of(options));
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return GeneOverlapCli.run(args.toArray(String[]::new),log,log);
        }
    }

    @Test void explicitUniversePreservesTextOrderingAndMissingIdentifiers() throws Exception {
        String a = input("a.tsv","set\tgene\tmissing\nA\tNA\t\nA\t\tfalse\nA\tabsent\tTRUE\nA\tNA\tfalse\n");
        String b = input("b.tsv","gene\tset\n\tB\nNA\tB\n");
        String u = input("u.tsv","gene\tmissing\nNA\t\n\tfalse\nX\t\nY\t\nX\t\nabsent\ttrue\n");
        assertEquals(0,run("pair","ok","--sets-a",a,"--sets-b",b,"--universe",u));
        try (var t = MilopyTable.open(dir.resolve("ok/overlaps.tsv"))) {
            var row = t.next();
            assertEquals("2",row.get(t.column("neither")));
            assertEquals("2",row.get(t.column("intersection")));
            assertEquals("Inf",row.get(t.column("odds_ratio")));
            assertEquals(1.0/6,Double.parseDouble(row.get(t.column("p_value"))),1e-14);
            assertNull(t.next());
        }
        try (var t = MilopyTable.open(dir.resolve("ok/intersections.tsv"))) {
            assertEquals("NA",t.next().get(2));
            assertEquals("",t.next().get(2));
            assertNull(t.next());
        }
        assertTrue(Files.readString(dir.resolve("ok/manifest.yaml")).contains("universe_sha256"));
    }

    @Test void paddedSelfAxisExcludesPaddingFromTheCorrectionFamily() throws Exception {
        String a = input("sets.tsv","set\tgene\nA\tx\nB\tx\nC\ty\nD\tx\n");
        assertEquals(0,run("matrix","self","--sets-a",a,"--genome-size","10","--adjust","bonferroni"));
        assertEquals(7,Files.readAllLines(dir.resolve("self/overlaps.tsv")).size());
        try (var t = MilopyTable.open(dir.resolve("self/adjusted-p-values.tsv"))) {
            assertEquals(List.of("set_a","B","C","D"),t.header);
            var first = t.next();
            assertEquals(0.6,Double.parseDouble(first.get(1)),1e-14);
            assertEquals("1.0",t.next().get(1));
        }
    }

    @Test void backgroundMismatchIsActionableAndAtomic() throws Exception {
        String a = input("sets.tsv","set\tgene\nA\toutside\n");
        String u = input("u.tsv","gene\ninside\n");
        for (String mode : List.of("pair","original")) {
            assertEquals(2,run(mode,mode,"--sets-a",a,"--sets-b",a,"--universe",u));
            assertTrue(Files.readString(dir.resolve(mode+"/WARNINGS.md")).contains("outside --universe"));
            assertFalse(Files.exists(dir.resolve(mode+"/overlaps.tsv")));
        }
    }

    @Test void distinguishesMissingPrerequisitesFromAmbiguousInputs() throws Exception {
        String a = input("sets.tsv","set\tgene\nA\tx\nB\ty\n");
        assertEquals(3,run("matrix","missing","--sets-a",dir.resolve("absent.tsv").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("--sets-a"));
        assertEquals(2,run("pair","many","--sets-a",a,"--sets-b",a,"--genome-size","5"));
        assertEquals(2,run("matrix","conflict","--sets-a",a,"--universe",a,"--genome-size","5"));
        assertEquals(2,run("matrix","tooSmall","--sets-a",a,"--genome-size","1"));
        assertFalse(Files.exists(dir.resolve("tooSmall/intersections.tsv")));
    }

    @Test void defaultAndOverrideSpeciesAreVisible() throws Exception {
        String a = input("sets.tsv","set\tgene\tmissing\nempty\tignored\ttrue\nother\tx\tfalse\n");
        assertEquals(0,run("matrix","default","--sets-a",a));
        assertTrue(Files.readString(dir.resolve("default/WARNINGS.md")).contains("23,000"));
        assertEquals(0,run("matrix","human","--sets-a",a,"--spec","hg19.gene"));
        assertTrue(Files.readString(dir.resolve("human/manifest.yaml")).contains("25000"));
        assertEquals(0,run("matrix","override","--sets-a",a,"--spec","hg19.gene","--genome-size","100"));
        assertTrue(Files.readString(dir.resolve("override/WARNINGS.md")).contains("precedence"));
    }
}
