/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class Mutpred2ScoresCliTest {
    @TempDir Path dir;
    static final String HEAD="chrom\tpos\tref\talt\ttranscript\tprotein";
    static final String Q="id\t"+HEAD+"\n";
    static final String S="build\t"+HEAD+"\tMutPred2_score\n";
    static final String A="GRCh38\t1\t7\tA\tG\tt.1\tp\t0.829\n";
    static final String B="GRCh38\t1\t7\tA\tG\tt.2\tp2\t0.1\n";
    static final String X="query\tchr1\t7\tA\tG\tt.1\tp\n";
    static final String E="id\tMutPred2_score\n";

    Path run(int expected, String query, String scores) throws IOException {
        Path in=dir.resolve("query"), src=dir.resolve("scores"), out=dir.resolve("out");
        if (query!=null) Files.writeString(in,query);
        var args=new ArrayList<>(List.of(scores==null?"evidence":"annotate","--input",in.toString(),"--out",out.toString()));
        if (scores!=null) {
            Files.writeString(src,scores);
            args.addAll(List.of("--scores",src.toString(),"--build","GRCh38"));
        }
        var buf=new ByteArrayOutputStream();
        try (var s=new PrintStream(buf)) {
            assertEquals(expected,Mutpred2ScoresCli.run(args.toArray(String[]::new),s,s),buf::toString);
        }
        if (expected!=0) {
            assertTrue(buf.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
            for (var name : List.of("annotations.tsv","evidence.tsv","summary.tsv")) assertFalse(Files.exists(out.resolve(name)));
        }
        return out;
    }

    String annotation(String query,String scores) throws IOException {
        return Files.readAllLines(run(0,Q+query,S+scores).resolve("annotations.tsv")).get(1);
    }

    @Test void exact() throws IOException {
        assertTrue(annotation(X,B+A).endsWith("\t1\t0.829\tok\tPP3_moderate\tred"));
    }
    @Test void repeated() throws IOException {
        assertTrue(annotation(X,A+A.replace("0.829","0.8290")).endsWith("\t2\t0.829\tok\tPP3_moderate\tred"));
    }
    @Test void conflicting() throws IOException {
        assertTrue(annotation(X,A+A.replace("0.829","0.12")).endsWith("\tNA\tconflicting_scores\tNA\tNA"));
    }
    @Test void mixedMissing() throws IOException {
        assertTrue(annotation(X,A+A.replace("0.829",".")).endsWith("\tNA\tconflicting_scores\tNA\tNA"));
    }
    @Test void missingScore() throws IOException {
        assertTrue(annotation(X,A.replace("0.829","NA")).endsWith("\tNA\tmissing_score\tNA\tNA"));
    }
    @Test void noVersionFallback() throws IOException {
        assertTrue(annotation(X.replace("t.1","t"),A).endsWith("\tNA\ttranscript_mismatch\tNA\tNA"));
    }
    @Test void proteinMismatch() throws IOException {
        assertTrue(annotation(X.replace("\tp\n","\tp2\n"),A+B).endsWith("\tNA\tprotein_mismatch\tNA\tNA"));
    }
    @Test void ambiguousEvenIfScoreEqual() throws IOException {
        var out=run(0,"id\tchrom\tpos\tref\talt\nx\t1\t7\tA\tG\n",S+A+B.replace("0.1","0.829"));
        assertTrue(Files.readString(out.resolve("annotations.tsv")).contains("\tambiguous_context\tNA\tNA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no usable score"));
    }
    @Test void unsupportedBuild() throws IOException { run(2,Q+X,S+A.replace("GRCh38","GRCh37")); }
    @Test void missingInput() throws IOException { run(3,null,null); }
    @Test void wrongScoreSource() throws IOException { run(2,"id\tMutPred_score\nx\t0.8\n",null); }
    @Test void duplicateId() throws IOException { run(2,Q+X+X,S+A); }
    @Test void duplicateAlleles() throws IOException { run(2,Q+X.replace("A\tG","A\tA"),S+A); }
    @Test void bounds() throws IOException {
        String[] scores={"0.010","0.197","0.391","0.39100000000000001","0.73699999999999999","0.737","0.829","0.932","1","NA"};
        String[] expected={"BP4_strong","BP4_moderate","BP4_supporting","indeterminate","indeterminate",
                "PP3_supporting","PP3_moderate","PP3_strong","PP3_strong","NA"};
        StringBuilder s=new StringBuilder(E);
        for (int i=0;i<scores.length;i++) s.append(i).append('\t').append(scores[i]).append('\n');
        var lines=Files.readAllLines(run(0,s.toString(),null).resolve("evidence.tsv"));
        assertEquals(11,lines.size());
        for (int i=0;i<scores.length;i++) assertEquals(expected[i],lines.get(i+1).split("\t")[3]);
    }
    @ParameterizedTest
    @ValueSource(strings={"-0.1","1.01","NaN","Inf","0.1;0.2","0.1,0.2","1.000000000000000001",""})
    void invalid(String s) throws IOException { run(2,E+"x\t"+s+"\n",null); }
}
