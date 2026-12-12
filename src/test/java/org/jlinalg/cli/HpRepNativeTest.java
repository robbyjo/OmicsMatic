/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HpRepNativeTest {
    @TempDir Path temporary;
    private Path fixture() throws Exception {
        return Path.of(getClass().getResource("/hprep-native/samples.tsv").toURI()).getParent();
    }
    private int score(Path samples, Path out, String... parameters) {
        var options = new java.util.ArrayList<>(List.of("score","--samples",samples.toString(),"--resolution","5000",
                "--range","10000","--chromosomes","2","--out",out.toString()));
        options.addAll(Arrays.asList(parameters));
        return HpRepNative.run(options.toArray(String[]::new),System.out,System.err);
    }
    @Test void actualUpstreamComparisonsIncludeZerosDuplicatesAndUnionAcrossEverySample() throws Exception {
        // Direct HPRep.R comparisons for the fixture using the independently executable fixed_reference.R.
        double[][] direct={{-.191946469675287,.124034734589208,-.291471700534356},
                {.356473865491464,-.216953485065866,-.540722151818813},
                {-.0467609764791412,-.327326835353989,-.928571428571429}};
        int[] h={0,1,3};
        for(int i=0; i<h.length; i++) {
            Path output=temporary.resolve("run"+h[i]);
            assertEquals(0,score(fixture().resolve("samples.tsv"),output,"--smooth",String.valueOf(h[i])));
            var table=Files.readAllLines(output.resolve("scores.tsv"));
            assertEquals(7,table.size());
            for(int p=0; p<3; p++) {
                String[] chr1=table.get(1+p).split("\t"), chr2=table.get(4+p).split("\t");
                assertEquals(direct[i][p],Double.parseDouble(chr1[3]),1e-13);
                assertEquals(3,Integer.parseInt(chr1[4]));
                assertEquals(0,Double.parseDouble(chr2[3]));
                assertEquals("0",chr2[5]);
            }
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("repeated contact assignments"));
            assertEquals(3,Files.readAllLines(output.resolve("results.tsv")).size());
            assertFalse(Files.exists(output.resolve("contact-cache")));
        }
    }

    @Test void compressedInputsAndOriginalTwoColumnAnchorFilesAreSupported() throws Exception {
        Path inputs=Files.createDirectory(temporary.resolve("inputs"));
        var manifest=new StringBuilder("sample\tnormalized\tanchors\n");
        for(String name:List.of("A","B","C")) {
            try(var gz=new GZIPOutputStream(Files.newOutputStream(inputs.resolve(name+".gz")))) {
                Files.copy(fixture().resolve(name+".normalized.txt"),gz);
            }
            var anchors=Files.readAllLines(fixture().resolve(name+".anchors.txt")).stream()
                    .map(line -> line.substring(0,line.lastIndexOf('\t'))).toList();
            Files.write(inputs.resolve(name+".anchors"),anchors);
            manifest.append(name).append('\t').append(name).append(".gz\t").append(name).append(".anchors\n");
        }
        Path result=temporary.resolve("result");
        assertEquals(0,score(Files.writeString(inputs.resolve("manifest.tsv"),manifest),result,"--smooth","0"));
        assertEquals(-.191946469675287,Double.parseDouble(Files.readAllLines(result.resolve("results.tsv"))
                .get(0).split("\t")[2]),1e-13);
    }

    @Test void preservesOriginalMatrixDropFailureAndRecordsSkippedMissingInputs() throws Exception {
        Path file=Files.writeString(temporary.resolve("one"),"chr start\nchr1 10000\nchr2 15000\n");
        String rows="sample\tnormalized\tanchors\nA\t"+fixture().resolve("A.normalized.txt")+"\t"+file
                +"\nB\t"+fixture().resolve("B.normalized.txt")+"\t"+file+"\n";
        Path m=Files.writeString(temporary.resolve("single.tsv"),rows);
        Path result=temporary.resolve("unavailable-h");
        assertEquals(2,score(m,result,"--smooth","1"));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("at least two anchor rows"));
        assertFalse(Files.exists(result.resolve("scores.tsv")));
        Files.writeString(file,"chr start\nchr1 10000\n");
        Path absentChromosome=temporary.resolve("absent-chromosome");
        assertEquals(2,score(m,absentChromosome,"--smooth","0"));
        assertTrue(Files.readString(absentChromosome.resolve("WARNINGS.md")).contains("No union anchor rows for chr2"));
        Files.writeString(file,"chr start\nchr1 10000\nchr2 15000\n");
        Files.writeString(m,rows.replace("A.normalized.txt","missing.txt"));
        Path skipped=temporary.resolve("skip");
        assertEquals(3,score(m,skipped,"--smooth","0"));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("Restore"));
    }

    @Test void actualChromosomeNamesAndCoordinatesSurviveAnExplicitSubset() throws Exception {
        Path out=temporary.resolve("only-second");
        assertEquals(0,score(fixture().resolve("samples.tsv"),out,"--smooth","1","--include-chromosomes","chr2"));
        var table=Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals(4,table.size());
        assertTrue(table.subList(1,4).stream().allMatch(line -> line.split("\t")[2].equals("chr2")));
        assertEquals(2,Files.readAllLines(out.resolve("strata.tsv")).stream().skip(1)
                .map(line -> line.split("\t")[3]).distinct().count());
        assertEquals(2,score(fixture().resolve("samples.tsv"),temporary.resolve("no-tuning-chr"),
                "--include-chromosomes","chr2","--tune-first","A","--tune-second","B","--seed","12345"));
    }

    @Test void nearConstantStratumUsesOriginalUncenteredWeight() {
        double[][] a={{1,1+1e-10},{1-1e-10,1+2e-10}}, b={{4,2},{5,3}};
        assertEquals(0,HpRepNative.correlation(a,b));
    }

    @Test void smoothingCrossesTheGapAndDoesNotPadAtEdges() {
        double[][] raw={{1,0,3,8},{8,2,4,0}};
        double[][] smoothed=HpRepNative.smooth(raw,1);
        assertArrayEquals(new double[]{.5,4.0/3,11.0/3,5.5},smoothed[0],1e-14);
        assertArrayEquals(new double[]{5,14.0/3,2,2},smoothed[1],1e-14);
        assertArrayEquals(new double[]{1,0,3,8},raw[0]);
        assertEquals(1,HpRepNative.correlation(raw,raw),1e-14);
    }
}
