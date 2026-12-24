/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscInferenceMatricesTest {
    @TempDir Path dir;
    private static final List<String> TRAITS = List.of("A","M","B");
    private static final List<String> PAIRS = List.of("A:A","A:M","A:B","M:M","M:B","B:B");
    private static final double VAR = 1.0/256;
    private static final String SCREEN = "ID TRAIT TARGET\nfirst A M\nsecond B M\n";
    private static final String RATIOS = "ID FAMILY ADJUSTED BASE\none all B A\ntwo all A M\n";

    private Path table(String text) throws IOException {
        return Files.writeString(Files.createTempFile(dir,"table ",".tsv"),text.replace(' ','\t'));
    }

    private Path matrix(List<String> labels,double[][] values) throws IOException {
        var result = new StringBuilder("id\t").append(String.join("\t",labels)).append('\n');
        for (int i=0;i<labels.size();i++) {
            result.append(labels.get(i));
            for (double x : values[i]) result.append('\t').append(x);
            result.append('\n');
        }
        return table(result.toString());
    }

    private static double[][] diagonal(int size,double variance) {
        double[][] x = new double[size][size];
        for (int i=0;i<size;i++) x[i][i] = variance;
        return x;
    }

    private Path s() throws IOException {
        return matrix(TRAITS,new double[][]{{.5,.125,.02},{.125,.4,-.1875},{.02,-.1875,.4375}});
    }

    private Path v() throws IOException {
        var values = diagonal(6,VAR);
        values[5][0] = values[0][5] = VAR/2;
        return matrix(PAIRS,values);
    }

    private Path run(int code,String profile,String... args) throws IOException {
        Path output = dir.resolve(UUID.randomUUID().toString());
        var input = new ArrayList<>(List.of("ldsc-tools","inference","--profile",profile,"--out",output.toString()));
        input.addAll(List.of(args));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(code,JLinAlgCli.run(input.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertEquals(code==0,Files.exists(output.resolve("decisions.tsv")));
        if (code!=0) {
            assertFalse(Files.exists(output.resolve("prepared.tsv")));
            assertTrue(log.toString(UTF_8).contains(code==3 ? "SKIP3" : "FAIL2"));
        }
        return output;
    }

    private Path screen(int code,Path s,Path v,String mapping) throws IOException {
        return run(code,"p131","--complete","true","--covariance",s.toString(),"--sampling",v.toString(),
                "--mapping",table(mapping).toString());
    }

    private static List<String> field(Path result,String file,String name) throws IOException {
        var lines = Files.readAllLines(result.resolve(file+".tsv"));
        int column = List.of(lines.get(0).split("\t")).indexOf(name);
        return lines.stream().skip(1).map(line -> line.split("\t",-1)[column]).toList();
    }

    @Test void screenUsesBothSidesOfTargetAndStrictCutoffs() throws IOException {
        Path s = s(), v = v();
        var out = screen(0,s,v,SCREEN);
        assertEquals(List.of("8.0","7.0"),field(out,"prepared","H2_Z"));
        assertEquals(List.of("2.0","-3.0"),field(out,"prepared","COV_Z"));
        var probabilities = field(out,"prepared","COV_P");
        assertEquals(.04550026389635842,Double.parseDouble(probabilities.get(0)),1e-14);
        assertEquals(.00269979606326019,Double.parseDouble(probabilities.get(1)),1e-14);
        assertEquals(List.of("1","1","2","2"),field(out,"decisions","TESTS"));
        assertEquals(List.of("INCLUDE","EXCLUDE","EXCLUDE","INCLUDE"),field(out,"decisions","Decision"));
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains(FollowupSupport.hash(s)) && manifest.contains(FollowupSupport.hash(v)));
        var replay = run(0,"p131","--input",out.resolve("prepared.tsv").toString(),"--complete","true");
        assertEquals(-1L,Files.mismatch(out.resolve("decisions.tsv"),replay.resolve("decisions.tsv")));
    }

    @Test void ratioUsesSamplingCovarianceOfDiagonalsAndReplaysBh() throws IOException {
        var out = run(0,"p140-delta","--covariance",s().toString(),"--sampling",v().toString(),
                "--mapping",table(RATIOS).toString(),"--adjustment","bh-computed","--complete","true");
        assertEquals(List.of("0.001953125","0.0"),field(out,"prepared","COV"));
        assertEquals(.875,Double.parseDouble(field(out,"decisions","RATIO").get(0)));
        double se = Math.sqrt(VAR*(1+.875*.875-.875))/.5;
        assertEquals(se,Double.parseDouble(field(out,"decisions","SE").get(0)),1e-14);
        var prepared = table("ID FAMILY ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV\n"
                + "one all 0.4375 0.0625 0.5 0.0625 0.001953125\ntwo all 0.5 0.0625 0.4 0.0625 0.0\n");
        var direct = run(0,"p140-delta","--input",prepared.toString(),"--adjustment","bh-computed","--complete","true");
        assertEquals(-1L,Files.mismatch(out.resolve("decisions.tsv"),direct.resolve("decisions.tsv")));
    }

    @Test void missingUncertaintyNeverSuppliesAZeroPOrShrinksTheDenominator() throws IOException {
        var values = diagonal(6,VAR);
        values[1][1] = 0;
        var out = screen(0,s(),matrix(PAIRS,values),SCREEN);
        assertEquals("NA",field(out,"prepared","COV_P").get(0));
        assertEquals("MISSING_COV_P",field(out,"decisions","Reason").get(0));
        assertEquals("2",field(out,"decisions","TESTS").get(2));
        values[0][0] = 0;
        out = screen(0,s(),matrix(PAIRS,values),SCREEN);
        assertEquals("UNKNOWN_DENOMINATOR",field(out,"decisions","Reason").get(3));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero sampling SE"));
    }

    @Test void badMatricesAndInvalidFamiliesFailWithoutPartialResults() throws IOException {
        Path s = s(), v = v();
        screen(2,s,v,"ID TRAIT TARGET\none A M\ntwo B A\n");
        screen(2,s,v,"ID TRAIT TARGET\none A M\ntwo A M\n");
        screen(2,s,v,"ID TRAIT TARGET\none A A\n");
        screen(2,s,v,"ID TRAIT TARGET\none X M\n");
        screen(2,s,table(Files.readString(v).replace("A:M","M:A")),SCREEN);
        var bad = diagonal(6,VAR);
        bad[0][4] = bad[4][0] = VAR*2;
        screen(2,s,matrix(PAIRS,bad),SCREEN);
        var points = diagonal(3,.25);
        points[0][1] = .4;
        screen(2,matrix(TRAITS,points),v,SCREEN);
        points[1][0] = .4;
        var indefinite = screen(0,matrix(TRAITS,points),v,SCREEN);
        assertTrue(Files.readString(indefinite.resolve("WARNINGS.md")).contains("S is not positive semidefinite"));
    }

    @Test void rejectsMixedInputsAndSkipsAbsentPrerequisites() throws IOException {
        String s = s().toString(), v = v().toString(), map = table(SCREEN).toString();
        run(2,"p140","--covariance",s,"--sampling",v,"--mapping",map);
        run(2,"p140-delta","--covariance",s,"--sampling",v);
        run(2,"p131","--complete","true","--input",map,"--covariance",s,"--sampling",v,"--mapping",map);
        run(3,"p131","--covariance",s,"--sampling",v,"--mapping",map);
        screen(3,Path.of(s),dir.resolve("missing"),SCREEN);
    }

    @Test void supportsTwentyNineCandidatesAndOneTarget() throws IOException {
        var labels = new ArrayList<String>();
        var map = new StringBuilder("ID TRAIT TARGET\n");
        labels.add("MDD");
        for (int i=1;i<=29;i++) {
            labels.add("T"+i);
            map.append("id").append(i).append(" T").append(i).append(" MDD\n");
        }
        var pairs = GenomicsemData.pairs(labels);
        var result = screen(0,matrix(labels,diagonal(30,.5)),matrix(pairs,diagonal(pairs.size(),VAR)),map.toString());
        assertEquals(Collections.nCopies(58,"29"),field(result,"decisions","TESTS"));
    }
}
