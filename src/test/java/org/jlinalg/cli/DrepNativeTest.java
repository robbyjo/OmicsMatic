/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DrepNativeTest {
    @TempDir Path dir;

    private Path write(String name,String data) throws Exception {
        return Files.writeString(dir.resolve(name),data);
    }

    private int run(String output,String... options) {
        var args=new ArrayList<>(List.of(options));
        args.add("--out");
        args.add(dir.resolve(output).toString());
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            return DrepCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void strictN50AndQuotedGenomeNamesFollowTheHistoricalRelease() throws Exception {
        write("river,one.fa",">a\nAAAAAA\n>b\nAAA\n>c\nAAA\n");
        Path list=write("genomes","river,one.fa\n");
        assertEquals(0,run("stats","genome-info","--genomes",list.toString()));
        var info=DelimitedData.read(dir.resolve("stats/genomeInformation.csv"));
        assertArrayEquals(new String[]{dir.resolve("river,one.fa").toString(),"12","3","river,one.fa"},info.rows().get(0));
    }

    @Test void cutoffsIncludeEqualityAndZeroDisablesTheOriginalContaminationFilter() throws Exception {
        Path info=write("info.csv","genome,length,completeness,contamination\nA,50000,90,5\nB,49999,95,1\nC,60000,89,2\nD,50000,96,7\n");
        assertEquals(0,run("filter","filter","--genome-info",info.toString(),"--completeness","90","--contamination","5"));
        assertEquals(2,Files.readAllLines(dir.resolve("filter/genomeInformation.csv")).size());
        assertEquals(0,run("zero","filter","--genome-info",info.toString(),"--completeness","90","--contamination","0"));
        assertEquals(3,Files.readAllLines(dir.resolve("zero/genomeInformation.csv")).size());
        assertEquals(0,run("none","filter","--genome-info",info.toString(),"--min-length","999999"));
        assertTrue(Files.readString(dir.resolve("none/WARNINGS.md")).contains("No genomes passed"));
    }

    @Test void chooseUsesCliWeightsAndFirstClusterOrderForTiesAndMissingScores() throws Exception {
        Path clusters=write("Cdb.csv","genome,secondary_cluster\nb,1_1\na,1_1\nc,1_1\nz,2_0\n");
        Path info=write("G.csv","genome,completeness,contamination,strain_heterogeneity,N50,length\n"+
                "a,98,1,50,100,110000\nb,98,1,50,100,120000\nc,99,0,,1000,80000\nz,90,0,0,10000,90000\n");
        assertEquals(0,run("rank","choose","--clusters",clusters.toString(),"--genome-info",info.toString()));
        assertEquals(List.of("genome,cluster,score","b,1_1,94.5","z,2_0,92.0"),Files.readAllLines(dir.resolve("rank/Wdb.csv")));
        assertTrue(Files.readAllLines(dir.resolve("rank/Sdb.csv")).contains("c,"));
        assertTrue(Files.exists(dir.resolve("rank/WARNINGS.md")));
        assertEquals(0,run("ignore","choose","--clusters",clusters.toString(),"--genome-info",info.toString(),
            "--ignore-genome-quality","true","--n50-weight","1","--size-weight","0"));
        assertTrue(Files.readAllLines(dir.resolve("ignore/Wdb.csv")).contains("c,1_1,3.0"));
    }

    @Test void secondaryUsesDirectedCoverageAndSelfComparisonsAndSingletonZero() throws Exception {
        Path pairs=write("Ndb.csv","reference,querry,ani,alignment_coverage,primary_cluster\n"+
            "C,C,0,0,2\nB,A,1,0.4,1\nA,B,1,1,1\nA,A,0,0,1\nB,B,0,0,1\n");
        assertEquals(0,run("split","secondary-clusters","--pairs",pairs.toString(),"--minimum-coverage","0.4","--secondary-ani","0.95"));
        var cl=DelimitedData.read(dir.resolve("split/Cdb.csv"));
        assertEquals(List.of("1_1","1_2","2_0"),cl.rows().stream().map(r->r[1]).toList());
        assertEquals(0,run("merge","secondary-clusters","--pairs",pairs.toString(),"--minimum-coverage","0.399"));
        assertEquals(List.of("1_1","1_1","2_0"),DelimitedData.read(dir.resolve("merge/Cdb.csv")).rows().stream().map(r->r[1]).toList());
    }

    @Test void primaryUsesSourceFloatPrecisionAndValidatesSymmetry() throws Exception {
        Path pairs=write("Mdb.csv","genome1,genome2,similarity\nb,b,1\na,b,0.95\nb,a,0.95\na,a,1\n");
        assertEquals(0,run("p2","primary-clusters","--pairs",pairs.toString(),"--primary-ani","0.95"));
        assertEquals(List.of("primary_cluster,genome","1,a","2,b"),Files.readAllLines(dir.resolve("p2/Cdb.csv")));
        assertEquals(0,run("p1","primary-clusters","--pairs",pairs.toString(),"--primary-ani","0.94"));
        assertEquals(List.of("primary_cluster,genome","1,a","1,b"),Files.readAllLines(dir.resolve("p1/Cdb.csv")));
        write("bad.csv","genome1,genome2,similarity\na,a,1\na,b,0.9\nb,a,0.8\nb,b,1\n");
        assertEquals(2,run("asym","primary-clusters","--pairs",dir.resolve("bad.csv").toString()));
        assertFalse(Files.exists(dir.resolve("asym/Cdb.csv")));
    }

    @Test void suppliedFastaCompletesQualityTableAndSuppliesRepresentativeInputs() throws Exception {
        write("a.fa",">a\nAAAAAA\n>b\nAAA\n>c\nAAA\n");
        Path list=write("listing","a.fa\n");
        Path quality=write("q.csv","genome,completeness,contamination\na.fa,90,5\n");
        Path clusters=write("membership.csv","genome,secondary_cluster\na.fa,1_0\n");
        assertEquals(0,run("accepted","filter","--genome-info",quality.toString(),"--genomes",list.toString(),"--min-length","12"));
        assertTrue(Files.readAllLines(dir.resolve("accepted/genomeInformation.csv")).contains("a.fa,90,5,12,3"));
        assertEquals(0,run("winner","choose","--clusters",clusters.toString(),"--genome-info",quality.toString(),"--genomes",list.toString()));
        assertEquals(65+Math.log10(3)/2,Double.parseDouble(DelimitedData.read(dir.resolve("winner/Wdb.csv")).rows().get(0)[2]),1e-12);
    }

    @Test void missingReciprocalMissingGenomeAndMissingFileLeaveOnlyDiagnostics() throws Exception {
        Path p=write("Ndb.csv","reference,querry,ani,alignment_coverage\nA,A,1,0\nB,B,1,0\nA,B,0.99,1\n");
        assertEquals(2,run("oneway","secondary-clusters","--pairs",p.toString()));
        assertTrue(Files.readString(dir.resolve("oneway/WARNINGS.md")).contains("Missing directed"));
        assertFalse(Files.exists(dir.resolve("oneway/Cdb.csv")));
        Path clusters=write("Cdb.csv","genome,secondary_cluster\nA,1\nB,1\n"),info=write("G.csv","genome,length,N50\nA,100,30\n");
        assertEquals(2,run("missing","choose","--clusters",clusters.toString(),"--genome-info",info.toString(),"--ignore-genome-quality","true"));
        assertFalse(Files.exists(dir.resolve("missing/Sdb.csv")));
        assertEquals(3,run("absent","genome-info","--genomes",dir.resolve("absent.txt").toString()));
    }
}
