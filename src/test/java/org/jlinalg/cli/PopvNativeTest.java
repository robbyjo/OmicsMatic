/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PopvNativeTest {
    @TempDir Path dir;
    private String file(String name,String data) throws IOException {return Files.writeString(dir.resolve(name),data).toString();}
    private int run(String op,String name,String... args) {
        var cli=new ArrayList<>(List.of(op,"--out",dir.resolve(name).toString()));cli.addAll(List.of(args));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {return PopvCli.run(cli.toArray(String[]::new),log,log);}
    }
    private String read(String out) throws IOException {return Files.readString(dir.resolve(out+"/predictions.tsv")).replace("\r\n","\n");}
    private String obo() throws IOException {
        return file("cl.obo","format-version: 1.2\n\n[Term]\nid: CL:0000000\nname: cell\n\n"+
            "[Term]\nid: CL:1\nname: alpha\nis_a: CL:0000000\n\n[Term]\nid: CL:2\nname: beta\nis_a: CL:0000000\n\n"+
            "[Term]\nid: CL:3\nname: leaf\nis_a: CL:1\nis_a: CL:2\n\n[Term]\nid: CL:4\nname: other\nis_a: CL:1\nis_a: CL:2\n");
    }
    @Test void majorityUsesSortedUnicodeAndCountsLiteralUnknowns() throws Exception {
        String x=file("x","cell_id\ta\tb\tc\td\nx\t\uD800\uDC00\t\uE000\t\uE000\t\uD800\uDC00\ny\tunknown\tNA\tNA\t.\n");
        assertEquals(0,run("consensus","votes","--predictions",x,"--methods","a,b,c,d"));
        assertTrue(read("votes").endsWith("x\t\uE000\t2\ny\tNA\t2\n"));
    }
    @Test void ontologyVoteUsesPredictionInsertionOrderAndDepthInNodes() throws Exception {
        String x=file("x","cell_id\trf\tpopv_onclass_prediction\nx\tother\tleaf\n");
        assertEquals(0,run("ontology-vote","v","--predictions",x,"--ontology",obo(),"--methods","rf,popv_onclass_prediction"));
        assertTrue(read("v").endsWith("x\tother\t1\t3\t0\n"));
    }
    @Test void historicalParentSetTieNeedsOriginalAncestorOrder() throws Exception {
        String x=file("x","cell_id\ta\tb\nx\tleaf\tother\n");
        String[] args={"--predictions",x,"--ontology",obo(),"--methods","a,b","--allowed-errors","0"};
        assertEquals(3,run("ontology-parent","ambiguous",args));
        var opts=new ArrayList<>(List.of(args));opts.addAll(List.of("--ancestor-order",file("order","label\tancestor\nleaf\tbeta\nleaf\talpha\nleaf\tcell\n")));
        assertEquals(0,run("ontology-parent","resolved",opts.toArray(String[]::new)));
        assertTrue(read("resolved").endsWith("x\tbeta\n"));
    }
    @Test void handlesSourceLastLabelAndMissingOnclassFailure() throws Exception {
        String o=obo(); String x=file("x","cell_id\tpopv_onclass_prediction\tb\nx\t\tleaf\n");
        assertEquals(2,run("ontology-vote","missing","--predictions",x,"--methods","popv_onclass_prediction,b","--ontology",o));
        assertEquals(2,run("consensus","incomparable","--predictions",x,"--methods","b,popv_onclass_prediction"));
        assertEquals(2,run("ontology-parent","empty-last","--predictions",x,"--methods","b,popv_onclass_prediction","--ontology",o));
    }
    @Test void svmBinarySigmoidIsOrientedToSecondClass() throws Exception {
        String m=file("model","{\"format\":\"omicsmatic.popv.classifier.v1\",\"kind\":\"svm\",\"features\":[\"x\"],\"classes\":[\"A\",\"B\"],\"folds\":[{\"coefficients\":[[1]],\"intercept\":[0],\"a\":[-1],\"b\":[0]}]}");
        assertEquals(0,run("predict-svm","svm","--model",m,"--expression",file("x","x\tcell_id\n0\tneg\n1000\tpos\n")));
        assertTrue(read("svm").endsWith("neg\tA\t0.5\t0.5\t0.5\npos\tB\t1.0\t0.0\t1.0\n"));
    }
    @Test void svmScattersFoldLocalMarginsBeforeNormalizingAndAveraging() throws Exception {
        String model="""
            {"format":"omicsmatic.popv.classifier.v1","kind":"svm","features":["x"],"classes":["A","B","C","D"],
            "folds":[{"class_indices":[0,2,3],"coefficients":[[0],[0],[0]],"a":[1,1,1],"b":[0,0,0],"intercept":[0,0,0]},
                     {"class_indices":[1],"coefficients":[[0]],"a":[1],"b":[0],"intercept":[0]}]}
            """;
        String x=file("expr","cell_id\tx\nsample\t3\n");
        assertEquals(0,run("predict-svm","folds","--model",file("fold.json",model),"--expression",x));
        String[] row=read("folds").split("\n")[1].split("\t");
        assertEquals("B",row[1]);assertEquals(0.5,Double.parseDouble(row[2]));
        assertArrayEquals(new double[]{1d/6,.5,1d/6,1d/6},Arrays.stream(row,3,7).mapToDouble(Double::parseDouble).toArray(),1e-15);
        assertEquals(2,run("predict-svm","unmapped","--model",file("unmapped.json",model.replace("\"class_indices\":[0,2,3],","")),"--expression",x));
    }
    @Test void forestCastsFeaturesToFloat32AndValidatesTree() throws Exception {
        String m="{\"format\":\"omicsmatic.popv.classifier.v1\",\"kind\":\"rf\",\"features\":[\"x\"],\"classes\":[\"A\",\"B\"],\"trees\":[{\"left\":[1,-1,-1],\"right\":[2,-1,-1],\"feature\":[0,-2,-2],\"threshold\":[1,-2,-2],\"leaf\":[null,[6,2],[0,1]]}]}";
        String x=file("x","cell_id\tx\nc\t1.00000001\n");
        assertEquals(0,run("predict-forest","forest","--model",file("m",m),"--expression",x));
        assertTrue(read("forest").endsWith("c\tA\t0.75\t0.75\t0.25\n"));
        assertEquals(2,run("predict-forest","cycle","--model",file("bad",m.replace("[1,-1,-1]","[0,-1,-1]")),"--expression",x));
    }
}
