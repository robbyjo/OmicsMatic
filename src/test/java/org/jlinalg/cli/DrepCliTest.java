/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DrepCliTest {
    @TempDir Path dir;
    private final PrintStream silent = new PrintStream(OutputStream.nullOutputStream());

    @Test void originalDefaultsDifferFromLaterReleases() throws Exception {
        var defaults = DrepCli.flags(Map.of());
        assertTrue(defaults.contains("ANImf"));
        assertFalse(defaults.contains("-sa")); // Original 2.6.2 default .99
        var options = Map.of("algorithm","fastANI","primary-ani","0.90","secondary-ani","0.95","minimum-coverage","0.30","processors","2");
        var flags = DrepCli.flags(options);
        assertEquals("0.30",flags.get(flags.indexOf("-nc")+1));
        assertEquals("0.95",flags.get(flags.indexOf("-sa")+1));
        assertFalse(flags.contains("--ignoreGenomeQuality"));
        assertThrows(IOException.class,() -> DrepCli.flags(Map.of("coverage-method","total","algorithm","fastANI")));
        assertThrows(IOException.class,() -> DrepCli.flags(Map.of("ignore-genome-quality","true","genome-info","scores.csv")));
    }

    @Test void readsRelativeFastaAndPreservesBasenames() throws Exception {
        Path source = Files.createDirectory(dir.resolve("folder with spaces"));
        Path fasta = Files.writeString(source.resolve("PCC7942.fna"),">chromosome\nACGT\n");
        Path list = Files.writeString(dir.resolve("genomes.list"),"folder with spaces/PCC7942.fna\n");
        var g = DrepOriginal.genomes(list,Files.createDirectory(dir.resolve("inputs")),"ANImf");
        assertEquals(fasta,g.get("PCC7942.fna").original());
        assertEquals(FollowupSupport.hash(fasta),FollowupSupport.hash(g.get("PCC7942.fna").upstream()));
        Files.writeString(list,"folder with spaces/PCC7942.fna\nfolder with spaces/PCC7942.fna\n");
        assertThrows(IOException.class,() -> DrepOriginal.genomes(list,Files.createDirectory(dir.resolve("duplicate")),"fastANI"));
    }

    @Test void missingRuntimeExitsThreeAndPublishesOnlyDiagnostic() throws Exception {
        Files.writeString(dir.resolve("a.fna"),">a\nACGT\n");
        Path list = Files.writeString(dir.resolve("genomes.list"),"a.fna\n");
        Path out = dir.resolve("skip");
        assertEquals(3,DrepCli.run(new String[]{"compare-original","--genomes",list.toString(),"--runtime-dir",dir.resolve("absent").toString(),"--out",out.toString()},silent,silent));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("bin/python"));
        assertFalse(Files.exists(out.resolve("data_tables")));
        assertEquals(2,DrepCli.run(new String[]{"compare-original","--genomes",list.toString(),"--out",out.toString()},silent,silent));
    }

    @Test void rejectsMalformedOrIneffectiveParameters() throws Exception {
        Path out = dir.resolve("invalid");
        assertEquals(2,DrepCli.run(new String[]{"dereplicate-original","--ignore-genome-quality","true","--completeness","70","--out",out.toString()},silent,silent));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("conflicts"));
        assertThrows(IllegalArgumentException.class,() -> DrepCli.flags(Map.of("primary-ani","NaN")));
    }

    @Test void secondaryRosterMustCoverWithinClusterPairsOnly() throws Exception {
        Path w = Files.createDirectory(dir.resolve("work"));
        Path t = Files.createDirectory(w.resolve("data_tables"));
        Files.createDirectories(w.resolve("log"));
        Files.writeString(w.resolve("log/warnings.txt"),"");
        Map<String,DrepOriginal.Genome> genomes = new LinkedHashMap<>();
        for (String name : List.of("A","B")) {
            Path p = dir.resolve(name);
            genomes.put(name,new DrepOriginal.Genome(p,p,"unused"));
        }
        Files.writeString(t.resolve("Bdb.csv"),"genome,location\nA,"+dir.resolve("A")+"\nB,"+dir.resolve("B")+"\n");
        Files.writeString(t.resolve("Cdb.csv"),"genome,primary_cluster,secondary_cluster,comparison_algorithm\nA,1,1_0,fastANI\nB,2,2_0,fastANI\n");
        Files.writeString(t.resolve("Mdb.csv"),"genome1,genome2,dist,similarity\nA,A,0,1\nA,B,.3,.7\nB,A,.3,.7\nB,B,0,1\n");
        String head = "reference,querry,ani,alignment_coverage\n";
        Files.writeString(t.resolve("Ndb.csv"),head+"A,A,1,1\nB,B,1,1\n");
        var result = DrepOutputs.inspect(w,genomes,false,"fastANI",new ArrayList<>());
        assertEquals(2L,result.get("secondary_rows"));
        Files.writeString(t.resolve("Ndb.csv"),head+"A,A,1,1\n");
        assertThrows(IOException.class,() -> DrepOutputs.inspect(w,genomes,false,"fastANI",new ArrayList<>()));
        Files.writeString(t.resolve("Ndb.csv"),head+"A,A,0,0\nB,B,1,1\n");
        assertThrows(IOException.class,() -> DrepOutputs.inspect(w,genomes,false,"fastANI",new ArrayList<>()));
    }
}
