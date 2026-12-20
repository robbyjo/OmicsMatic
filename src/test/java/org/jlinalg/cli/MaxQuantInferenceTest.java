/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantInferenceTest {
    @TempDir Path root;
    static final String H="id\tSequence\tProteins\tScore\n";
    static final String SUBSETS="0\tAAAA\tX;A;B;D\t1\n1\tBBBB\tA;D\t2\n2\tCCCC\tB\t3\n";

    private Path run(int code,Path p,String reporters) throws IOException {
        Path out=root.resolve(UUID.randomUUID().toString());
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(code,MaxQuantTmtCli.run(new String[]{"infer","--peptides",p.toString(),
                    "--out",out.toString(),"--reporters",reporters},stream,stream),log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) for (var file:List.of("assignments","groups","proteins","summary","unique","razor"))
            assertFalse(Files.exists(out.resolve(file+".tsv")));
        return out;
    }

    private Path execute(int code,String rows) throws IOException {
        return run(code,Files.writeString(root.resolve("input"),H+rows),"none");
    }

    private static String read(Path out,String name) throws IOException {
        return Files.readString(out.resolve(name+".tsv"));
    }

    @Test void equalSupportAndAmbiguousSubsets() throws IOException {
        var out=execute(0,SUBSETS);
        assertTrue(read(out,"assignments").contains("0\tAAAA\tA;B\tno\tB\tSCORE"));
        assertTrue(read(out,"groups").contains("A\tA;D\tA;D\tX\tA;D\tX\t2\t1\t1\t0\t3\t0"));
        assertTrue(read(out,"groups").contains("B\tB\tB\tX\tB\tX\t2\t1\t2\t0\t4\t0"));
        assertTrue(read(out,"proteins").contains("X\t1\tA;B\tA;B"));
        assertFalse(Files.exists(out.resolve("unique.tsv")));
    }

    @Test void noForcedOwnerOnTiedGroupScore() throws IOException {
        var out=execute(0,SUBSETS.replace("B\t3","B\t2.00"));
        assertTrue(read(out,"assignments").contains("0\tAAAA\tA;B\tno\t\tTIE"));
        assertTrue(read(out,"summary").contains("tie\t1\n"));
        assertTrue(read(out,"groups").contains("\t2\t1\t1\t1\t"));
    }

    @Test void keepMissingValuesAndUnmappedRows() throws IOException {
        var out=execute(0,SUBSETS.replace("B\t3","B\tNaN")+"3\tSSSS\t\tNaN\n");
        assertTrue(read(out,"assignments").contains("A;B\tno\t\tMISSING_SCORE"));
        assertTrue(read(out,"assignments").contains("3\tSSSS\t\tNA\t\tUNMAPPED"));
        assertTrue(read(out,"groups").contains("\tNA\t1\n"));
        assertTrue(read(out,"summary").contains("missing_scores\t2\n"));
    }

    @Test void majorityIsRelativeToEachCandidate() throws IOException {
        var out=execute(0,SUBSETS+"5\tFFFF\tA;D\tNaN\n");
        assertTrue(read(out,"proteins").contains("X\t1\tA;B\tB"));
        assertTrue(read(out,"assignments").contains("0\tAAAA\tA;B\tno\tA\tCOUNT"));
    }

    @Test void nestedEvidenceDoesNotCreatePhantomGroups() throws IOException {
        var out=execute(0,"0\tAAA\tA;C;D\t2\n1\tBBB\tA;C\t3\n2\tCCC\tC\t1\n3\tDDD\tC\t8\n");
        assertTrue(read(out,"groups").contains("C\tC\tA;C;D\t\tA;C\t\t4\t4\t4\t0\t14\t0"));
        assertTrue(read(out,"summary").contains("groups\t1\n"));
    }

    @Test void sizeBeforeScoreAndNoTransitiveUnion() throws IOException {
        var out=execute(0,"0\tAAA\tA\t1\n1\tBBB\tA;B\t1\n2\tCCC\tA;C\t1\n3\tDDD\tB;C\t1000\n");
        assertTrue(read(out,"assignments").contains("1\tBBB\tA;B\tno\tA\tCOUNT"));
        assertTrue(read(out,"assignments").contains("3\tDDD\tB;C\tno\t\tTIE"));
        assertTrue(read(out,"summary").contains("groups\t3\n"));
    }

    @Test void compressedReorderedInputIgnoresPublishedColumns() throws IOException {
        Path original=execute(0,SUBSETS);
        Path p=root.resolve("duplicate.txt.gz");
        try (var gz=new GZIPOutputStream(Files.newOutputStream(p))) {
            gz.write(("Protein group IDs\tid\tSequence\tProteins\tScore\tUnique (Groups)\n"+
                    "wrong\t2\tCCCC\tB\t3\tanything\n"+
                    "42\t1\tBBBB\tD;A\t2\tno\n"+
                    "7\t0\tAAAA\tD;B;A;X\t1\tyes\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path permuted=run(0,p,"none");
        for (String key:List.of("assignments","proteins","groups","summary"))
            assertEquals(read(original,key),read(permuted,key));
    }

    @Test void decimalScoresAreSummedWithoutBinaryTieBreaking() throws IOException {
        String text="0\tA\tA;B\t1.0\n1\tC\tA\t0.1\n2\tD\tA\t0.2\n3\tF\tB\t0.3\n4\tG\tB\t0\n";
        assertTrue(read(execute(0,text),"assignments").contains("0\tA\tA;B\tno\t\tTIE"));
    }

    @Test void independentMeasurementPolicies() throws IOException {
        var buffer=new StringBuilder(H.stripTrailing()+"\t"+String.join("\t",MaxQuantRollup.NAMES)+"\n");
        int n=1;
        for (String line:SUBSETS.split("\n")) {
            buffer.append(line).append(("\t"+n).repeat(30)).append("\n");
            n*=2;
        }
        var out=run(0,Files.writeString(root.resolve("tmt"),buffer),"tmt10");
        assertTrue(read(out,"unique").contains("B\t1"+"\t4.0".repeat(20)+"\t4".repeat(10)+"\n"));
        assertTrue(read(out,"razor").contains("B\t2"+"\t5.0".repeat(20)+"\t5".repeat(10)+"\n"));
        assertTrue(read(out,"razor").contains("A\t1"+"\t2.0".repeat(20)+"\t2".repeat(10)+"\n"));
    }

    @Test void noMappedGroups() throws IOException {
        for (String rows:List.of("","0\tPEPTIDE\t\tNaN\n")) {
            var out=execute(0,rows);
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
            assertTrue(read(out,"summary").contains("groups\t0\n"));
        }
    }

    @Test void rejectDuplicateEvidenceAndCorruptScores() throws IOException {
        for (String s:List.of("0\tGGG\tC\t3","3\tAAAA\tF\t1","3\tEEE\tC;C\t0","3\tEEE\tD;\t0",
                "3\tEEE\tD; E\t1","3\tEEE\tC\tInf","3\tEEE\tC\t-3","3\tEEE\tC\t",
                "3\tEEE\tC\t1e10000","3\t\tC\t1","3\tEEE\tC"))
            execute(2,SUBSETS+s+"\n");
    }

    @Test void missingInputAndIncompleteChannels() throws IOException {
        run(3,root.resolve("absent"),"none");
        run(2,Files.writeString(root.resolve("metadata"),H+SUBSETS),"tmt10");
        run(2,root.resolve("metadata"),"all");
    }
}
