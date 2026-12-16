/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PeacokCodesTest {
    @TempDir Path temp;
    private int run(String input, String dest) throws Exception {
        try (var log = new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return PeacokCli.run(new String[]{"annotate-codes","--input",temp.resolve(input).toString(),
                    "--out",temp.resolve(dest).toString()}, log, log);
        }
    }
    @Test void preservesOrderBranchesDuplicateCodingAndRootText() throws Exception {
        Files.writeString(temp.resolve("codes"),"coding\tmeaning\tnode_id\tparent_id\tselectable\n"
                + "001\tLeaf\t33\t12\tY\n-1\tTop, group\t5\t0\tN\n001\tSecond root\t2\t0\tY\n"
                + "X\tBranch\t12\t5\tY\n");
        assertEquals(0,run("codes","valid"));
        assertEquals(List.of("coding\tmeaning\tnode_id\tparent_id\tselectable\tlevel\troot_node_id\troot",
                "001\tLeaf\t33\t12\tY\t2\t5\tTop| group", "-1\tTop| group\t5\t0\tN\t0\t5\tTop| group",
                "001\tSecond root\t2\t0\tY\t0\t2\tSecond root", "X\tBranch\t12\t5\tY\t1\t5\tTop| group"),
                Files.readAllLines(temp.resolve("valid/codes.tsv")));
    }
    @Test void signedNodeIdsCanBeRootsAndParents() throws Exception {
        Files.writeString(temp.resolve("signed"),"coding\tmeaning\tnode_id\tparent_id\nA\tParent\t-11\t0\nB\tChild\t-9\t-11\n");
        assertEquals(0,run("signed","signed-out"));
        assertTrue(Files.readString(temp.resolve("signed-out/codes.tsv")).contains("B\tChild\t-9\t-11\t1\t-11\tParent"));
    }
    @Test void encodingFailureIdentifiesHowToRetry() throws Exception {
        Files.write(temp.resolve("latin"),"coding\tmeaning\na\tcrèche\n".getBytes(java.nio.charset.StandardCharsets.ISO_8859_1));
        assertEquals(2,run("latin","bad-encoding"));
        assertTrue(Files.readString(temp.resolve("bad-encoding/WARNINGS.md")).contains("--encoding"));
    }
    @Test void flatDictionaryPreservesCodesAndMeaning() throws Exception {
        String contents="coding\tmeaning\n001\tOne, first\n";
        Files.writeString(temp.resolve("flat"),contents);
        assertEquals(0,run("flat","out"));
        assertEquals(contents,Files.readString(temp.resolve("out/codes.tsv")));
    }
    @Test void invalidGraphsFailWithoutPublishingPartialRows() throws Exception {
        for (String data : List.of("a\tA\t1\t2\nb\tB\t2\t1\n","a\tA\t3\t8\n","a\tA\t3\t0\nb\tB\t3\t0\n")) {
            String tag=Integer.toHexString(data.hashCode());
            Files.writeString(temp.resolve(tag),"coding\tmeaning\tnode_id\tparent_id\n"+data);
            assertEquals(2,run(tag,"out-"+tag));
            assertFalse(Files.exists(temp.resolve("out-"+tag+"/codes.tsv")));
        }
    }
    @Test void missingDictionaryGivesActionableSkip() throws Exception {
        assertEquals(3,run("missing","skip"));
        assertTrue(Files.readString(temp.resolve("skip/WARNINGS.md")).contains("Restore"));
    }
}
