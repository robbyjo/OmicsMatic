/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PlinkBlocksCliTest {
    @TempDir Path dir;

    @BeforeEach void write() throws IOException {
        Files.writeString(dir.resolve("input.bim"),"1 a 0 100 A G\n1 b 0 109 T A\n");
        Files.writeString(dir.resolve("input.blocks"),"* a b\n");
        Files.writeString(dir.resolve("input.blocks.det"),"CHR BP1 BP2 KB NSNPS SNPS\n1 100 109 .01 2 a|b\n");
        Files.writeString(dir.resolve("query"),"TARGET\tLENGTH_BP\ntie\t10\n");
    }

    private Path run(int expected, String name, String op, String... extra) {
        Path dest = dir.resolve(name);
        var args = new ArrayList<>(List.of("--task","blocks","--operation",op,
                "--out",dest.toString(),"--no-log","--no-config"));
        if (op.equals("review")) args.addAll(List.of("--reports",dir.resolve("input").toString(),
                "--bim",dir.resolve("input.bim").toString()));
        else args.addAll(List.of("--bfile",dir.resolve("input").toString(),"--home",dir.resolve("absent").toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var output = new PrintStream(bytes)) {
            assertEquals(expected,PlinkToolsCli.run(args.toArray(String[]::new),output,output),bytes::toString);
        }
        return dest;
    }

    @Test void reviewSealedInputsAndProtectOutput() throws Exception {
        Path results = run(0,"out","review","--region","1:100-109","--targets",dir.resolve("query").toString());
        assertTrue(Files.readString(results.resolve("WARNINGS.md")).contains("population"));
        assertTrue(Files.readString(results.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertTrue(Files.readString(results.resolve("target-lengths.tsv")).contains("tie\t10\t"));
        assertTrue(Files.isRegularFile(results.resolve("region.tsv")));
        Path blocks = results.resolve("blocks.tsv");
        String original = Files.readString(blocks);
        run(2,"out","review");
        assertEquals(original,Files.readString(blocks));
    }

    @Test void distinguishZeroBlocksFromMissingFile() throws Exception {
        Files.writeString(dir.resolve("input.blocks"),"");
        Files.writeString(dir.resolve("input.blocks.det"),"CHR BP1 BP2 KB NSNPS SNPS\n");
        Path empty = run(0,"empty","review");
        assertEquals(1,Files.readAllLines(empty.resolve("lengths.tsv")).size());
        Files.delete(dir.resolve("input.blocks"));
        Path missing = run(3,"missing","review");
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("input.blocks"));
        assertFalse(Files.exists(missing.resolve("blocks.tsv")));
    }

    @Test void removePartialTablesAndGiveRemedy() throws Exception {
        Files.writeString(dir.resolve("input.blocks"),"* a c\n");
        Path failed = run(2,"failed","review");
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("membership"));
        assertFalse(Files.exists(failed.resolve("blocks.tsv")));
        assertFalse(Files.exists(failed.resolve("work")));
    }

    @Test void requireValidModeAndExplicitAnalysisChoices() throws Exception {
        run(2,"filter","review","--hwe","0.01");
        run(2,"forgot","call");
        run(2,"threshold","call","--phenotype","ignore","--profile","p235");
        run(2,"conflict","call","--phenotype","ignore","--profile","p235","--hwe","0.01","--blocks-min-maf","0.1");
        run(2,"zero","call","--phenotype","ignore","--hwe","0");
        run(2,"infinite","call","--phenotype","ignore","--blocks-max-kb","Infinity");
        Path skipped = run(3,"runtime","call","--phenotype","require");
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(skipped.resolve("blocks.tsv")));
    }

    @Test void strictlyGreaterMafAndInclusiveCallRate() {
        assertEquals("LOW_MAF",PlinkBlocksCli.criterion("A","C",20,20,2));
        assertEquals("PRE_HWE",PlinkBlocksCli.criterion("A","C",20,20,3));
        assertEquals("PRE_HWE",PlinkBlocksCli.criterion("T","G",15,20,2));
        assertEquals("LOW_CALL",PlinkBlocksCli.criterion("T","G",14,20,2));
        assertEquals("LOW_CALL",PlinkBlocksCli.criterion("T","G",0,20,0));
        assertEquals("NON_SNP",PlinkBlocksCli.criterion("A","AT",20,20,10));
        assertEquals("NON_SNP",PlinkBlocksCli.criterion("T","T",20,20,10));
        assertEquals("NON_SNP",PlinkBlocksCli.criterion("0","T",20,20,0));
    }
}
