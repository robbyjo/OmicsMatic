/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class LimmaGeneSetCliTest {
    @TempDir Path dir;
    private Path stats, sets;

    @BeforeEach void inputs() throws IOException {
        stats = Files.writeString(dir.resolve("scores.tsv"),
                "feature_id\tA\tB\nα\t-3\t-2\nβ\t-1\t1\nγ\t0\t2\nNA\t1\t7\nδ\t3\t8\n");
        sets = Files.writeString(dir.resolve("sets.tsv"),
                "set_id\tfeature_id\nends\tα\nends\tδ\nlast\tNA\nlast\tδ\n");
    }

    private Path run(int expected, String... flags) throws Exception {
        Path dest = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("limma-tools", "gene-set", "--statistics", stats.toString(),
                "--gene-sets", sets.toString(), "--out", dest.toString(), "--no-log", "--no-config"));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var text = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), text, text), log.toString(UTF_8));
        }
        if (expected > 0) {
            String marker = expected == 2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString(UTF_8).contains(marker),log.toString(UTF_8));
            assertFalse(Files.exists(dest.resolve("results.tsv")));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        }
        return dest;
    }

    private List<String[]> rows(String... opts) throws Exception {
        return Files.readAllLines(run(0,opts).resolve("results.tsv")).stream()
                .skip(1).map(line -> line.split("\t",-1)).toList();
    }

    @Test void pooledAndGroupedAdjustmentRetainMembershipOrder() throws Exception {
        var raw = rows();
        assertEquals(List.of("A/ends","A/last","B/ends","B/last"),
                raw.stream().map(r -> r[0]+"/"+r[1]).toList());
        assertEquals("NA",raw.get(0)[13]);
        assertEquals(.06407328063283986,Double.parseDouble(raw.get(0)[11]),1e-14);
        assertEquals("mixed",raw.get(0)[3]);
        for (String family : List.of("set","column","all")) {
            var table = rows("--family",family);
            for (var r : table) {
                var values = table.stream().filter(k -> family.equals("all") ||
                        (family.equals("set") ? k[1].equals(r[1]) : k[0].equals(r[0])))
                        .mapToDouble(k -> Double.parseDouble(k[11])).sorted().toArray();
                double bh = 1;
                for (int i=0; i<values.length; i++)
                    if (values[i]>=Double.parseDouble(r[11]))
                        bh = Math.min(bh,values[i]*values.length/(i+1));
                assertEquals(bh, Double.parseDouble(r[13]),1e-14);
            }
        }
    }

    @Test void doubledTailRemainsUnclipped() throws Exception {
        var out = run(0,"--alternative","two.sided","--family","set");
        String[] r = Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        assertEquals(1.22717000731555248, Double.parseDouble(r[11]),1e-14);
        assertEquals("P_ABOVE_ONE",r[14]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(r[14]));
    }

    @Test void zeroVarianceAndFullSetAreFlagged() throws Exception {
        Files.writeString(stats,"feature_id\tconstant\nα\t1\nδ\t1\nβ\t1\n");
        Files.writeString(sets,"set_id\tfeature_id\nsub\tα\nall\tα\nall\tβ\nall\tδ\n");
        var table = rows("--family","column");
        assertEquals("CONSTANT",table.get(0)[14]);
        assertEquals("FULL",table.get(1)[14]);
        assertEquals("1.0",table.get(1)[11]);
        run(2,"--alternative","up");
    }

    @Test void simulationIsReproducible() throws Exception {
        String[] flags = {"--method","simulation","--seed","902","--nsim","199","--family","set"};
        var a = rows(flags);
        var b = rows(flags);
        for (int i=0; i<a.size(); i++) {
            assertArrayEquals(a.get(i),b.get(i));
            assertEquals("NA",a.get(i)[6]);
            assertTrue(Double.parseDouble(a.get(i)[11]) >= .005);
        }
    }

    @Test void explicitCorrelationChangesTail() throws Exception {
        var table = rows("--method","correlated","--df","7","--correlation","0.2","--alternative","up");
        assertNotEquals(rows("--alternative","up").get(1)[11],table.get(1)[11]);
    }

    @Test void skipsAbsentFiles() throws Exception {
        Path present = stats;
        stats = dir.resolve("absent"); run(3);
        stats = present; sets = dir.resolve("absent"); run(3);
    }

    @Test void invalidFamiliesAndIgnoredParametersAreRejected() {
        assertDoesNotThrow(() -> {
            run(2,"--family","auto");
            run(2,"--method","simulation");
            run(2,"--seed","9");
            run(2,"--method","correlated","--df","0","--correlation","0.1");
            run(2,"--correlation","0.2");
            run(2,"--method","simulation","--seed","5","--nsim","0");
        });
    }

    @Test void membershipMustMatchLiterally() throws Exception {
        for (String bad : List.of("set_id\tfeature_id\nx\tα\nx\tα\n","set_id\tfeature_id\nx\tΓ\n",
                "set_id\tfeature_id\n","set_id\tfeature_id\tother\nx\tα\tx\n")) {
            Files.writeString(sets,bad);
            run(2);
        }
    }

    @Test void scoresMustBeCompleteAndUnique() throws Exception {
        for (String value : List.of("NA","-Inf","1e-999","NaN","1e1000","")) {
            Files.writeString(stats,"feature_id\tstatistic\nα\t"+value+"\nδ\t5\nNA\t-1\n");
            run(2);
        }
        Files.writeString(stats,"feature_id\tx\nα\t1\nα\t2\nδ\t1\nNA\t2\n");
        run(2);
    }
}
