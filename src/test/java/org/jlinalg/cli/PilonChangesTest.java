/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PilonChangesTest {
    @TempDir Path dir;

    private Path file(String name, String text) throws IOException {
        Path target = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(target))) { out.write(text.getBytes(StandardCharsets.UTF_8)); }
        } else Files.writeString(target, text);
        return target;
    }
    private int check(String changes, String draft, String polished) throws IOException {
        return PilonChanges.validate(file("edits.txt.gz", changes), file("old.fa", draft), file("new.fa.gz", polished));
    }

    @Test void completeRoundChecksBothHaplotypesAndEmptySideBoundaries() throws Exception {
        String edits = "c:1 c_pilon:1-2 . GG\nc:2 c_pilon:4 C T\nc:4-5 c_pilon:6 TA .\n"
                + "c:8 c_pilon:8-9 . AR\n";
        String old = ">c description\nACGTACN\n>gi|name|\nTG\n";
        String polished = ">gi|name|pilon test\nTG\n>c_pilon\nggaTg\nCNaR\n>pilon_novel_001\nNT\n";
        assertEquals(4, check(edits, old, polished));
        int rc = PilonChanges.run(new String[]{"changes", "--changes", dir.resolve("edits.txt.gz").toString(),
                "--draft", dir.resolve("old.fa").toString(), "--polished", dir.resolve("new.fa.gz").toString(),
                "--out", dir.resolve("out").toString()}, System.out, System.err);
        assertEquals(0, rc);
        assertEquals("1\t4\t1\t0\t0\t2\t1\t0\t0\t0\t3\t5\t2\t0\t0", Files.readAllLines(dir.resolve("out/summary.tsv")).get(1));
        assertEquals("c:4-5\tc_pilon:6\t3\t5\t5\t5\tTA\t.\tdeletion\t-2",
                Files.readAllLines(dir.resolve("out/events.tsv")).get(3));
        assertTrue(Files.readString(dir.resolve("out/fasta-check.tsv")).contains("c\tc_pilon\tverified\t7\t9\t4\t4\n"));
        assertTrue(Files.readString(dir.resolve("out/fasta-check.tsv")).contains("output_only_novel"));
    }

    @Test void twoScaffoldsAndRepeatedPilonRoundsRetainReportedCoordinates() throws Exception {
        String changes = "chr:part:2-4 chr:part_pilon:2-3 CTN AG\n"
                + "x|y:1-2 x|y|pilon:1-2 GC ST\nx|y:3 x|y|pilon:3 T N\n";
        assertEquals(3, check(changes, ">x|y\nGCT\n>chr:part\nACTNG\n", ">chr:part_pilon\nAAGG\n>x|y|pilon\nSTN\n"));
        assertEquals(0, check("", ">x_pilon\nnNgTry\n", ">x_pilon_pilon\nNNGTRY\n"));
    }

    @Test void duplicateOverlapOffsetsAndIncorrectAlleleSpansFail() throws Exception {
        for (String s : new String[]{"a:1 a_pilon:1 . .", "a:1 a_pilon:1 CT A", "a:1-1 a_pilon:1 A T",
                "a:1 a_pilon:1 A ?","a:0 a_pilon:0 A T","a:3 a_pilon:4 T A","a:1 a_pilon:1 A T extra",
                "a:1 a_pilon:1 . G\na:1 a_pilon:2 A T", "a:2 a_pilon:2 C T\na:1 a_pilon:1 A G",
                "a:1 z:1 A T\nb:1 z:1 A T"}) {
            var err = assertThrows(IOException.class, () -> check(s + "\n", ">a\nAC\n", ">a_pilon\nTC\n"));
            assertTrue(err.getMessage().contains("line"), err.getMessage());
        }
    }

    @Test void verifiesReportedAllelesAndInterveningBasesEvenWhenLengthMatches() throws Exception {
        String s = "c:2 c_pilon:2 C G\n";
        assertThrows(IOException.class, () -> check(s, ">c\nATG\n", ">c_pilon\nAGG\n"));
        assertThrows(IOException.class, () -> check(s, ">c\nACG\n", ">c_pilon\nAAG\n"));
        assertThrows(IOException.class, () -> check(s, ">c\nACG\n", ">c_pilon\nTGG\n"));
        assertThrows(IOException.class, () -> check("", ">c\nACG\n", ">c_pilon\nACG\n>unknown\nT\n"));
        assertThrows(IOException.class, () -> check("", ">c\nACG\n>c\nACG\n", ">c_pilon\nACG\n"));
        assertThrows(IOException.class, () -> check("c:5 c_pilon:5 . A\n", ">c\nACG\n", ">c_pilon\nACGA\n"));
    }

    @Test void scansLongUnwrappedRecordsAtBufferBoundaries() throws Exception {
        String prefix = "A".repeat(16377), suffix = "C".repeat(20000);
        assertEquals(1, check("c:16378-16381 c_pilon:16378-16379 TTNN GC\n",
                ">c\n" + prefix + "TTNN" + suffix + "\n", ">c_pilon\n" + prefix + "GC" + suffix));
    }

    @Test void emptyProvidedLedgerSucceedsMissingFileSkipsOrUnpairedFastaFails() throws Exception {
        Path changes = file("empty.changes", "");
        String[] args = {"changes","--changes",changes.toString(),"--out",dir.resolve("empty").toString()};
        assertEquals(0, PilonChanges.run(args, System.out, System.err));
        assertTrue(Files.readString(dir.resolve("empty/summary.tsv")).startsWith("scaffolds_with_changes"));
        args[2] = dir.resolve("missing").toString();
        args[4] = dir.resolve("unavailable").toString();
        assertEquals(3, PilonChanges.run(args, System.out, System.err));
        assertEquals(2, PilonChanges.run(new String[]{"changes","--changes",changes.toString(),"--draft",changes.toString(),
                "--out",dir.resolve("unpaired").toString()}, System.out, System.err));
        assertFalse(Files.exists(dir.resolve("unpaired/events.tsv")));
    }

    @Test void auditRecoversOnlyUnlistedBasePairsWithBothCoordinatesOnReorderedScaffolds() throws Exception {
        Path changes = file("known.changes","a:2 a_pilon:2-3 . GG\n");
        Path draft = file("original.fa.gz",">a\nACCT\n>b\nTGC\n");
        Path polished = file("revised.fa",">b_pilon\nTGA\n>a_pilon\nAGGCGT\n");
        assertThrows(IOException.class, () -> PilonChanges.validate(changes,draft,polished));
        Path output = dir.resolve("review");
        assertEquals(0,PilonChanges.run(new String[]{"changes","--draft",draft.toString(),"--polished",polished.toString(),
                "--changes",changes.toString(),"--unreported","audit","--out",output.toString()},System.out,System.err));
        assertEquals("draft_id\tdraft_pos1\tdraft_base\tpolished_id\tpolished_pos1\tpolished_base\n"
                + "b\t3\tC\tb_pilon\t3\tA\na\t3\tC\ta_pilon\t5\tG\n",
                Files.readString(output.resolve("unreported-differences.tsv")));
        assertTrue(Files.readString(output.resolve("fasta-check.tsv")).contains("a\ta_pilon\tunreported_differences\t4\t6\t1\t3\n"));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("completed-with-warnings"));
        var audit = PilonChanges.auditOriginal(changes,draft,polished,dir.resolve("other.tsv"));
        assertEquals(1,audit.verifiedEvents()); assertEquals(2L,audit.unreportedBases());
        assertEquals(-1, Files.mismatch(dir.resolve("other.tsv"),output.resolve("unreported-differences.tsv")));
    }

    @Test void auditRemainsStrictOnAllelesAndUnreportedLengthChanges() throws Exception {
        Path changes=file("known.changes","a:2 a_pilon:2 C T\n");
        Path draft=file("old.fa",">a\nACG\n");
        for (String seq : new String[]{"AAG","ATTG","AT"})
            assertThrows(IOException.class, () -> PilonChanges.auditOriginal(changes,draft,file("new.fa",">a_pilon\n"+seq+"\n"),dir.resolve("diff.tsv")));
        assertEquals(2,PilonChanges.run(new String[]{"changes","--changes",changes.toString(),"--unreported","audit",
                "--out",dir.resolve("no-pair").toString()},System.out,System.err));
    }
}
