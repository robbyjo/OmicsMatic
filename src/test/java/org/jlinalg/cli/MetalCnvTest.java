/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class MetalCnvTest {
    @TempDir Path temp;

    private static final String G = "ENSG00000000001";
    private static final String H = "ENSG00000000002";
    private static final String INPUT = "GENE CNV_type BETA SE P N";
    private static final String FIRST = G + " del .3 .7 .045500263896358414 100";
    private static final String SECOND = G + " del -.6 .2 .31731050786291415 400";
    private static final String EAS = "EAS_GENE EAS_P EAS_BETA EAS_SE EAS_CNV_type start end seqname gene_name";
    private static final String META = "META_GENE META_P META_Zscore META_CNV_type start end seqname gene_name";
    private static final String EAS_ROW = G + " .31731050786291415 -3 .5 del 10 100 chr1 X";
    private static final String META_ROW = G + " .0455 2 del 10 100 chr1 X";
    private static final String PERM = "PERM GENE CNV_type P";

    private String input(String header, String... rows) throws IOException {
        String body = header + "\n" + String.join("\n",rows) + "\n";
        return Files.writeString(Files.createTempFile(temp,"gene calls ", ".tsv"),
                body.replace(' ','\t')).toString();
    }

    private Path run(int expected, String mode, String... options) {
        Path out = temp.resolve("run");
        var args = new ArrayList<>(List.of("--cnv",mode));
        args.addAll(List.of(options));
        args.addAll(List.of("--out",out.toString(),"--no-config","--no-log"));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,MetalNative.run(args.toArray(String[]::new),console,console),log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"),log::toString);
            for (String name : List.of("genes.tsv","audit.tsv","thresholds.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
        } else {
            for (String name : List.of("WARNINGS.md","manifest.yaml","analysis-status.json"))
                assertTrue(Files.isRegularFile(out.resolve(name)),name);
        }
        return out;
    }

    private static Map<String,Map<String,String>> table(Path dir, String file, String header) throws IOException {
        var lines = Files.readAllLines(dir.resolve(file));
        assertEquals(header.replace(' ','\t'),lines.get(0));
        String[] names = header.split(" ");
        var rows = new HashMap<String,Map<String,String>>();
        for (String line : lines.subList(1,lines.size())) {
            String[] fields = line.split("\t",-1);
            assertEquals(names.length,fields.length,line);
            var row = new HashMap<String,String>();
            for (int i=0; i<names.length; ++i) row.put(names[i],fields[i]);
            String key = row.containsKey("method") ? row.get("method") : row.get("GENE") + "/" + row.get("CNV_type");
            assertNull(rows.put(key,row),key);
        }
        return rows;
    }

    private static void number(Map<String,String> row, String col, double expected) {
        assertEquals(expected,Double.parseDouble(row.get(col)),1e-11,col);
    }

    private Map<String,Map<String,String>> pool(String eas, String eur) throws IOException {
        Path dir = run(0,"p114","--eas",eas,"--eur",eur);
        return table(dir,"genes.tsv","GENE CNV_type N Z P log10P Direction Q df I2 log10HetP below_cutoff");
    }

    @Test void keepsTheUnionAndSeparatesDeletionAndDuplicationOfTheSameGene() throws IOException {
        var rows = pool(input(INPUT,FIRST,G + " dup -.2 1 .045500263896358414 50"),
                input(INPUT,H + " dup 4 5 1e-8 22",SECOND));
        assertEquals(Set.of(G+"/del",G+"/dup",H+"/dup"),rows.keySet());
        // Signed normal scores from P are +2 and -1. Multiplication by sqrt(N) cancels them.
        var pair = rows.get(G+"/del");
        assertEquals("+-",pair.get("Direction"));
        number(pair,"N",500);
        number(pair,"Z",0);
        number(pair,"P",1);
        number(pair,"log10P",0);
        number(pair,"Q",5);
        number(pair,"df",1);
        number(pair,"I2",80);
        number(pair,"log10HetP",Math.log10(.02534731867746825));
        assertEquals("false",pair.get("below_cutoff"));
        var duplicationOnlyInEas = rows.get(G+"/dup");
        assertEquals("-?",duplicationOnlyInEas.get("Direction"));
        number(duplicationOnlyInEas,"N",50);
        number(duplicationOnlyInEas,"Z",-2);
        number(duplicationOnlyInEas,"df",0);
        var eur = rows.get(H+"/dup");
        assertEquals("?+",eur.get("Direction"));
        number(eur,"log10P",-8);
        assertEquals("true",eur.get("below_cutoff"));
    }

    @Test void weightsByRowSampleSizeInsteadOfStandardError() throws IOException {
        var rows = pool(input(INPUT,G + " del 20 1 .045500263896358414 400"),
                input(INPUT,G + " del .001 5 .31731050786291415 100"));
        var row = rows.get(G+"/del");
        number(row,"Z",Math.sqrt(5));
        number(row,"P",.02534731867746825);
        number(row,"Q",0);
        assertEquals("++",row.get("Direction"));
    }

    @Test void preservesLogTailWhenOrdinaryCombinedProbabilityUnderflows() throws IOException {
        var rows = pool(input(INPUT,G + " dup 1 3 1e-230 120"),
                input(INPUT,G + " dup 1 4 1e-230 120"));
        double logP = Double.parseDouble(rows.get(G+"/dup").get("log10P"));
        assertTrue(Double.isFinite(logP) && logP < -450 && logP > -460);
        assertEquals("true",rows.get(G+"/dup").get("below_cutoff"));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "BAD del .3 .7 .5 10",
            "ENSG0000000001 del .3 .7 .5 10",
            "ENSG00000000001.1 del .3 .7 .5 10",
            "ENSG00000000001 loss .3 .7 .5 10",
            "ENSG00000000001 del NaN .7 .5 10",
            "ENSG00000000001 del 0 .7 .5 10",
            "ENSG00000000001 del .3 0 .5 10",
            "ENSG00000000001 del .3 -1 .5 10",
            "ENSG00000000001 del .3 .7 0 10",
            "ENSG00000000001 del .3 .7 1.1 10",
            "ENSG00000000001 del .3 .7 1e-800 10",
            "ENSG00000000001 del .3 .7 .5 0",
            "ENSG00000000001 del .3 .7 .5 10.5",
            "ENSG00000000001 del .3 .7 .5"
    })
    void malformedStudyDoesNotPublishPartialResults(String bad) throws IOException {
        run(2,"p114","--eas",input(INPUT,H + " dup .3 .7 .5 10",bad),"--eur",input(INPUT,SECOND));
    }

    @Test void rejectsDuplicateStudyGeneAndType() throws IOException {
        run(2,"p114","--eas",input(INPUT,FIRST,SECOND),"--eur",input(INPUT,SECOND));
    }

    @Test void rejectsReusingTheSameStudyPath() throws IOException {
        String path = input(INPUT,FIRST);
        run(2,"p114","--eas",path,"--eur",path);
    }

    @Test void rejectsUnexpectedHeaders() throws IOException {
        run(2,"p114","--eas",input("GENE CNV_type BETA SE N P",FIRST),"--eur",input(INPUT,SECOND));
    }

    @Test void missingStudyIsSkipped() throws IOException {
        run(3,"p114","--eas",input(INPUT,FIRST),"--eur",temp.resolve("unavailable").toString());
    }

    @Test void checksDepositedDataWithoutInferringASecondAssociation() throws IOException {
        Path dir = run(0,"audit","--eas",input(EAS,EAS_ROW),"--meta",input(META,
                G + " 1e-5 4.417 dup 10 100 chr1 X",META_ROW,H + " 3.17e-5 4.161 del 55 78 chr2 X"));
        var rows = table(dir,"audit.tsv","GENE CNV_type gene_name EAS_P EAS_Z META_P META_Zscore below_cutoff coverage");
        assertEquals(Set.of(G+"/del",G+"/dup",H+"/del"),rows.keySet());
        var both = rows.get(G+"/del");
        assertEquals("EAS_AND_META",both.get("coverage"));
        number(both,"EAS_Z",-1);
        number(both,"META_Zscore",2);
        number(both,"META_P",.0455);
        assertEquals("META_ONLY",rows.get(G+"/dup").get("coverage"));
        assertEquals("NA",rows.get(G+"/dup").get("EAS_Z"));
        assertEquals("true",rows.get(G+"/dup").get("below_cutoff"));
        assertEquals("false",rows.get(H+"/del").get("below_cutoff"));
        assertFalse(Files.exists(dir.resolve("genes.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"dup 10 100 chr1 X", "del 12 100 chr1 X",
            "del 10 101 chr1 X", "del 10 100 chr2 X", "del 10 100 chr1 Y"})
    void rejectsMissingGeneEventOrMismatchedAnnotation(String suffix) throws IOException {
        run(2,"audit","--eas",input(EAS,EAS_ROW),"--meta",input(META,G+" .0455 2 "+suffix));
    }

    @Test void rejectsDuplicateCombinedRow() throws IOException {
        run(2,"audit","--eas",input(EAS,EAS_ROW),"--meta",input(META,META_ROW,META_ROW));
    }

    @Test void missingCombinedTableIsSkipped() throws IOException {
        run(3,"audit","--eas",input(EAS,EAS_ROW),"--meta",temp.resolve("unavailable").toString());
    }

    private static List<String> panels(int count) {
        var rows = new ArrayList<String>();
        for (int i=0; i<2; ++i) {
            for (int j=0; j<count; ++j) {
                String id = "ENSG" + String.format(Locale.ROOT,"%011d",j+1);
                rows.add((i+1)+" "+id+" del "+((i*count+j+1)/1000.0));
            }
        }
        return rows;
    }

    @Test void interpolatesPerPermutationMinimaAndPooledLowerTailSeparately() throws IOException {
        // First two pooled P values are .001 and .002, while the minima are .001 and .022.
        var rows = panels(21);
        Collections.reverse(rows);
        Path dir = run(0,"permutations","--permutations",input(PERM,rows.toArray(String[]::new)));
        var thresholds = table(dir,"thresholds.tsv","method permutations tests threshold");
        assertEquals(Set.of("MIN_PER_PERMUTATION","POOLED_LOWEST_FIVE_PERCENT"),thresholds.keySet());
        var minima = thresholds.get("MIN_PER_PERMUTATION");
        number(minima,"permutations",2);
        number(minima,"threshold",.00205);
        number(thresholds.get("POOLED_LOWEST_FIVE_PERCENT"),"threshold",.00105);
        assertFalse(Files.exists(dir.resolve("genes.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"duplicate","changedEvent","missingTest","gap","onePanel","tooFew","zeroP"})
    void rejectsIncompleteOrInvalidPermutations(String issue) throws IOException {
        var rows = panels(issue.equals("tooFew") ? 9 : 21);
        switch (issue) {
            case "duplicate" -> rows.add(rows.get(0));
            case "changedEvent" -> rows.set(0,rows.get(0).replace("del","dup"));
            case "missingTest" -> rows.remove(0);
            case "gap" -> rows.replaceAll(s -> s.startsWith("2 ") ? "3"+s.substring(1) : s);
            case "onePanel" -> rows.subList(21,42).clear();
            case "zeroP" -> rows.set(0,"1 "+G+" del 0");
        }
        run(2,"permutations","--permutations",input(PERM,rows.toArray(String[]::new)));
    }

    @Test void missingPermutationsAreSkipped() {
        run(3,"permutations","--permutations",temp.resolve("missing").toString());
    }
}
